"""Structure triage for protein preparation review.

Reads the first model of a PDB file with no molecular library (numpy, plus
scipy when present) and reports what a preparer has to look at before trusting
the structure: chains and gaps, missing side-chain atoms, alternate locations,
heavy-atom overlaps, metal sites (including empty Cys/His clusters typical of
AlphaFold models), disulfides, het groups, and per-residue confidence
(pLDDT or B-factor).

Every finding carries the atom indices it concerns, in file order, so a viewer
can highlight it. Findings are review prompts, not diagnoses: tags follow the
provenance levels of SKILL.md ([D] source-backed, [I] inference, [G] general
practice). Checklist IDs refer to protein_prep_checklist.pdf.
"""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from protein_spa.viz._util import error

STANDARD_HEAVY = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9, "GLY": 4,
    "HIS": 10, "ILE": 8, "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11, "PRO": 7, "SER": 6,
    "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}
VARIANTS = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "HSD": "HIS", "HSE": "HIS", "HSP": "HIS",
            "CYX": "CYS", "CYM": "CYS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "MSE": "MET"}
AMINO = set(STANDARD_HEAVY) | set(VARIANTS)
NUCLEIC = {"A", "C", "G", "U", "T", "DA", "DC", "DG", "DT", "DU", "ADE", "CYT", "GUA", "THY", "URA"}
WATER = {"HOH", "WAT", "SOL", "TIP3", "TIP3P", "TIP4", "TIP4P", "OPC", "DOD", "H2O"}
METALS = {"ZN", "FE", "FE2", "CU", "CU1", "MN", "MG", "CA", "CO", "NI", "CD", "HG", "NA", "K"}
STRUCTURAL_METALS = METALS - {"NA", "K"}
CAPS = {"ACE", "NME", "NMA", "NH2"}
LIPIDS = {"POPC", "POPE", "POPG", "POPS", "DOPC", "DOPE", "DPPC", "DMPC", "DLPC", "CHL1", "CHOL", "CLR",
          "PIP2", "PIP3", "PT5", "PIO", "PCW", "LHG", "PEE", "PGW", "OLA", "OLC", "LPP", "Y01", "PLM", "MYR"}
EXCIPIENTS = {"GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "SO4", "PO4", "ACT", "DMS", "FMT", "MPD",
              "TRS", "EPE", "MES", "BME", "CL", "IOD", "BR", "NO3", "SCN", "IMD", "CIT", "TLA", "MLI",
              "ACY", "AZI", "NH4", "BU3", "PE4", "12P", "15P", "HEZ", "IPA", "EOH", "MOH"}
BACKBONE = {"N", "CA", "C", "O", "OXT", "P", "OP1", "OP2", "O5'", "C5'", "C4'", "C3'", "O3'"}
CLASH_CUTOFF = 2.2      # heavy-atom overlap, Angstrom
SEVERE_CLASH = 1.5
METAL_LIGAND_CUTOFF = 2.8


# --------------------------------------------------------------------------- parsing

def read_pdb(path: str | Path) -> dict:
    """First-model ATOM/HETATM records plus the header facts triage needs."""
    path = Path(path).expanduser().resolve()
    records, conect, links, missing_465, lines = [], [], [], [], []
    header: dict = {"title": "", "method": "", "resolution": None, "cell": None}
    titles, in_model, model_seen = [], False, 0
    with path.open("r", errors="replace") as handle:
        for line in handle:
            tag = line[:6]
            if tag == "MODEL ":
                model_seen += 1
                in_model = model_seen == 1
                continue
            if tag == "ENDMDL":
                if model_seen >= 1:
                    in_model = False
                    break
                continue
            if tag in ("ATOM  ", "HETATM") and (model_seen == 0 or in_model):
                try:
                    xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
                except ValueError:
                    continue
                occ = _float(line[54:60], 1.0)
                b = _float(line[60:66], 0.0)
                name = line[12:16].strip()
                element = line[76:78].strip().upper() or re.sub(r"[^A-Z]", "", name.upper())[:1]
                lines.append(line.rstrip("\r\n"))
                records.append((tag.strip(), line[6:11].strip(), name, line[16:17].strip(),
                                line[17:21].strip().upper(), line[21:22], line[22:26].strip(),
                                line[26:27].strip(), xyz, occ, b, element))
            elif tag == "TITLE ":
                titles.append(line[10:80].strip())
            elif tag == "EXPDTA":
                header["method"] = line[10:80].strip()
            elif tag == "CRYST1":
                try:
                    header["cell"] = [float(line[6:15]), float(line[15:24]), float(line[24:33]),
                                      float(line[33:40]), float(line[40:47]), float(line[47:54])]
                except ValueError:
                    pass
            elif tag == "REMARK" and line[7:10] == "  2" and "RESOLUTION." in line:
                m = re.search(r"([0-9.]+)\s+ANGSTROM", line)
                header["resolution"] = float(m.group(1)) if m else None
            elif tag == "REMARK" and line[7:10] == "465":
                m = re.match(r"REMARK 465 +(?:\d+ +)?([A-Z0-9]{3}) +(\S) +(-?\d+)([A-Z]?)\s*$", line.rstrip())
                if m:
                    missing_465.append((m.group(2), m.group(1), m.group(3)))
            elif tag == "CONECT":
                parts = [line[i:i + 5].strip() for i in range(6, len(line.rstrip("\n")), 5)]
                parts = [p for p in parts if p]
                conect.extend((parts[0], other) for other in parts[1:])
            elif tag == "LINK  ":
                links.append(((line[12:16].strip(), line[17:20].strip(), line[21], line[22:26].strip()),
                              (line[42:46].strip(), line[47:50].strip(), line[51], line[52:56].strip())))
            elif tag == "HEADER":
                header["classification"] = line[10:50].strip()
    header["title"] = " ".join(titles).strip()
    n = len(records)
    if n == 0:
        raise ValueError("No ATOM/HETATM records in the first model")
    cols = list(zip(*records))
    atoms = {
        "record": np.array(cols[0]), "serial": np.array(cols[1]), "name": np.array(cols[2]),
        "altloc": np.array(cols[3]), "resname": np.array(cols[4]), "chain": np.array(cols[5]),
        "resseq": np.array(cols[6]), "icode": np.array(cols[7]),
        "xyz": np.array(cols[8], dtype=float), "occupancy": np.array(cols[9], dtype=float),
        "b": np.array(cols[10], dtype=float), "element": np.array(cols[11]),
    }
    return {"path": str(path), "header": header, "atoms": atoms, "n_atoms": n, "lines": lines,
            "conect": conect, "links": links, "missing_465": missing_465, "models": max(1, model_seen)}


def _float(text: str, default: float) -> float:
    try:
        return float(text)
    except ValueError:
        return default


# --------------------------------------------------------------------------- helpers

def _residue_groups(atoms: dict) -> list[dict]:
    """Residues in file order: chain, number, insertion code, name, atom indices."""
    keys = list(zip(atoms["chain"].tolist(), atoms["resseq"].tolist(), atoms["icode"].tolist(), atoms["resname"].tolist()))
    residues, index = [], {}
    for i, key in enumerate(keys):
        if key not in index:
            index[key] = len(residues)
            residues.append({"chain": key[0], "resseq": key[1], "icode": key[2], "resname": key[3],
                             "atoms": [], "record": atoms["record"][i]})
        residues[index[key]]["atoms"].append(i)
    return residues


def _label(res: dict) -> str:
    chain = res["chain"].strip() or "_"
    return f"{chain}/{res['resname']}{res['resseq']}{res['icode']}"


def _atom_label(atoms: dict, i: int) -> str:
    chain = atoms["chain"][i].strip() or "_"
    alt = f"[{atoms['altloc'][i]}]" if atoms["altloc"][i] else ""
    return f"{chain}/{atoms['resname'][i]}{atoms['resseq'][i]}{atoms['icode'][i]}/{atoms['name'][i]}{alt}"


def _pairs_within(xyz: np.ndarray, cutoff: float) -> np.ndarray:
    """Index pairs (i<j) closer than cutoff. scipy when available, else a cell grid."""
    if len(xyz) < 2:
        return np.empty((0, 2), dtype=int)
    try:
        from scipy.spatial import cKDTree
        return np.array(sorted(cKDTree(xyz).query_pairs(cutoff)), dtype=int).reshape(-1, 2)
    except ImportError:
        pass
    cells = defaultdict(list)
    keys = np.floor(xyz / cutoff).astype(int)
    for i, k in enumerate(map(tuple, keys)):
        cells[k].append(i)
    pairs = []
    offsets = [(a, b, c) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)]
    for k, members in cells.items():
        for off in offsets:
            other = cells.get((k[0] + off[0], k[1] + off[1], k[2] + off[2]))
            if not other:
                continue
            for i in members:
                for j in other:
                    if i < j and np.sum((xyz[i] - xyz[j]) ** 2) < cutoff * cutoff:
                        pairs.append((i, j))
    return np.array(sorted(set(pairs)), dtype=int).reshape(-1, 2)


def _sphere(xyz: np.ndarray, indices: list[int]) -> dict:
    pts = xyz[indices]
    center = pts.mean(axis=0)
    radius = float(np.max(np.linalg.norm(pts - center, axis=1))) if len(pts) > 1 else 0.0
    return {"center": [round(float(v), 3) for v in center], "radius": round(max(radius, 4.0) + 3.0, 2)}


def _finding(findings: list, xyz: np.ndarray, category: str, severity: str, title: str, detail: str,
             atoms: list[int], checklist: str = "", provenance: str = "[G]") -> None:
    atoms = sorted(set(int(a) for a in atoms))
    findings.append({
        "id": f"{category}-{len(findings) + 1}", "category": category, "severity": severity,
        "title": title, "detail": detail, "atoms": atoms, "checklist": checklist,
        "provenance": provenance, **(_sphere(xyz, atoms) if atoms else {}),
    })


# --------------------------------------------------------------------------- triage

def triage_structure(structure_file: str, max_findings_per_category: int = 200) -> dict:
    """Inventory a PDB structure for preparation review.

    Reports chains, sequence gaps and chain breaks, missing side-chain heavy
    atoms, alternate locations, heavy-atom overlaps (< 2.2 A, not bonded),
    metal sites and empty Cys/His clusters, disulfides, het groups
    (ligands, ions, lipids, likely crystallisation additives), and per-residue
    confidence (AlphaFold pLDDT when detected, otherwise B-factor).

    Each finding lists atom indices in file order (first model) and a sphere
    (center/radius, Angstrom) for focusing a viewer. Severity is a review
    priority (action/review/info), never a verdict on the structure.
    """
    path = Path(structure_file).expanduser()
    if not path.is_file():
        return error("structure_not_found", f"No such file: {path}")
    if path.suffix.lower() not in {".pdb", ".ent"}:
        return error("structure_format_unsupported", "Triage reads PDB files (.pdb/.ent).",
                     hints=["Convert mmCIF to PDB first, e.g. with gemmi convert."])
    try:
        parsed = read_pdb(path)
    except (OSError, ValueError) as exc:
        return error("structure_unreadable", str(exc))
    atoms, header = parsed["atoms"], parsed["header"]
    xyz = atoms["xyz"]
    heavy = atoms["element"] != "H"
    residues = _residue_groups(atoms)
    findings: list[dict] = []
    warnings: list[str] = []

    # ---- confidence model detection
    text = (header["title"] + " " + path.name).upper()
    b = atoms["b"]
    is_alphafold = ("ALPHAFOLD" in text or path.name.upper().startswith("AF-")) and b.min() >= 0 and b.max() <= 100
    method = header["method"] or ("PREDICTED (AlphaFold)" if is_alphafold else "unknown")

    # ---- chains, gaps, breaks, missing atoms
    chains: dict[str, dict] = {}
    polymer_residues = [r for r in residues if r["resname"] in AMINO or r["resname"] in NUCLEIC]
    by_chain = defaultdict(list)
    for r in polymer_residues:
        by_chain[r["chain"]].append(r)
    name_index = {}
    for i in range(parsed["n_atoms"]):
        name_index[(atoms["chain"][i], atoms["resseq"][i], atoms["icode"][i], atoms["name"][i])] = i
    for chain_id, rs in by_chain.items():
        seqs = [int(r["resseq"]) if r["resseq"].lstrip("-").isdigit() else None for r in rs]
        gaps = []
        for a, b_res, sa, sb in zip(rs[:-1], rs[1:], seqs[:-1], seqs[1:]):
            c = name_index.get((chain_id, a["resseq"], a["icode"], "C"))
            n = name_index.get((chain_id, b_res["resseq"], b_res["icode"], "N"))
            dist = float(np.linalg.norm(xyz[c] - xyz[n])) if c is not None and n is not None else None
            jump = (sb - sa - 1) if sa is not None and sb is not None else 0
            if jump > 0 or (dist is not None and dist > 2.0):
                gaps.append((a, b_res, jump, dist))
        chains[chain_id] = {"chain": chain_id.strip() or "_", "residues": len(rs),
                            "first": rs[0]["resseq"], "last": rs[-1]["resseq"],
                            "type": "protein" if rs[0]["resname"] in AMINO else "nucleic",
                            "gaps": len(gaps)}
        for a, b_res, jump, dist in gaps:
            what = f"{jump} residue(s) unmodelled" if jump > 0 else f"chain break (C-N {dist:.1f} A)"
            ends = [i for i in a["atoms"] + b_res["atoms"] if atoms["name"][i] in ("C", "N", "CA")]
            _finding(findings, xyz, "gap", "review" if jump > 0 else "action",
                     f"Gap {_label(a)} -> {_label(b_res)}",
                     f"{what}. Model it, or cap both ends (ACE/NME) away from the binding site.",
                     ends, "III.2, III.3", "[D] Hahn §5.1.1 p.15 for loops/caps; detection [G]")
    for r in polymer_residues:
        canonical = VARIANTS.get(r["resname"], r["resname"])
        expected = STANDARD_HEAVY.get(canonical)
        if expected is None:
            continue
        present = {atoms["name"][i] for i in r["atoms"] if heavy[i] and atoms["name"][i] != "OXT"}
        if r["resname"] == "MSE":
            present = {"SD" if n == "SE" else n for n in present}
        if len(present) < expected:
            _finding(findings, xyz, "missing_atoms", "review", f"Incomplete side chain {_label(r)}",
                     f"{len(present)}/{expected} heavy atoms present; rebuild with a rotamer library and inspect contacts.",
                     r["atoms"], "III.1", "[D] Hahn §5.1.1 p.15")

    # ---- modified / nonstandard polymer residue names
    variant_counts = Counter(r["resname"] for r in polymer_residues if r["resname"] in VARIANTS)

    # ---- alternate locations and partial occupancy
    alt_atoms = np.flatnonzero(atoms["altloc"] != "")
    alt_res = defaultdict(list)
    for i in alt_atoms:
        alt_res[(atoms["chain"][i], atoms["resseq"][i], atoms["icode"][i], atoms["resname"][i])].append(int(i))
    for key, idx in list(alt_res.items())[:max_findings_per_category]:
        labels = sorted({atoms["altloc"][i] for i in idx})
        _finding(findings, xyz, "altloc", "review", f"Alternate locations {key[0].strip() or '_'}/{key[3]}{key[1]}{key[2]}",
                 f"Conformers {','.join(labels)}; choose by density and occupancy, do not default silently to A.",
                 idx, "II.10, III.4", "[D] Hahn §4.4 p.8, §5.1.1 p.15")
    low_occ = np.flatnonzero((atoms["occupancy"] < 1.0) & (atoms["altloc"] == ""))
    if len(low_occ):
        _finding(findings, xyz, "occupancy", "review", f"{len(low_occ)} atoms with occupancy < 1 (no altloc)",
                 "Partially occupied atoms without alternates; check whether they matter for the site.",
                 low_occ.tolist()[:2000], "II.7", "[D] Hahn §4.4 p.8, p.24")

    # ---- het inventory
    het_groups = defaultdict(list)
    waters = 0
    for r in residues:
        if r["resname"] in WATER:
            waters += 1
            continue
        if r["resname"] in AMINO or r["resname"] in NUCLEIC:
            continue
        het_groups[r["resname"]].append(r)
    hets = []
    for name, rs in sorted(het_groups.items()):
        n_atoms = len(rs[0]["atoms"])
        kind = ("cap" if name in CAPS else "metal/ion" if name in METALS or n_atoms == 1
                else "lipid" if name in LIPIDS else "likely additive" if name in EXCIPIENTS else "ligand/cofactor")
        hets.append({"resname": str(name), "copies": len(rs), "atoms_per_copy": n_atoms, "kind": kind,
                     "instances": [_label(r) for r in rs][:50]})
        if kind in ("ligand/cofactor", "lipid", "likely additive"):
            sev = "review"
            advice = {"ligand/cofactor": "Decide individually whether to keep; check bond orders/charges against a trusted SMILES.",
                      "lipid": "Lipid/detergent: decide whether the membrane context is modelled explicitly.",
                      "likely additive": "Probable crystallisation additive; generally removed unless present in the assay."}[kind]
            for r in rs[:max_findings_per_category]:
                _finding(findings, xyz, "het", sev, f"{kind}: {_label(r)}", advice, r["atoms"],
                         "I.4, II.12, IV.1", "[D] Hahn §5.1 pp.14-15, §5.1.2 p.16")

    # ---- heavy-atom overlaps
    heavy_idx = np.flatnonzero(heavy)
    pairs = _pairs_within(xyz[heavy_idx], CLASH_CUTOFF)
    pairs = heavy_idx[pairs] if len(pairs) else pairs
    res_of = np.empty(parsed["n_atoms"], dtype=int)
    for k, r in enumerate(residues):
        res_of[r["atoms"]] = k
    serial_to_index = {s: i for i, s in enumerate(atoms["serial"])}
    bonded = set()
    for a, c in parsed["conect"]:
        ia, ic = serial_to_index.get(a), serial_to_index.get(c)
        if ia is not None and ic is not None:
            bonded.add((min(ia, ic), max(ia, ic)))
    for (n1, r1, c1, s1), (n2, r2, c2, s2) in parsed["links"]:
        i1 = name_index.get((c1, s1, "", n1))
        i2 = name_index.get((c2, s2, "", n2))
        if i1 is not None and i2 is not None:
            bonded.add((min(i1, i2), max(i1, i2)))
    clashes = []
    for i, j in pairs:
        i, j = int(i), int(j)
        ri, rj = res_of[i], res_of[j]
        if ri == rj or (min(i, j), max(i, j)) in bonded:
            continue
        ai, aj = atoms["altloc"][i], atoms["altloc"][j]
        if ai and aj and ai != aj:
            continue
        ni, nj = atoms["name"][i], atoms["name"][j]
        if ni == "SG" and nj == "SG":
            continue
        if atoms["resname"][i] in METALS or atoms["resname"][j] in METALS:
            continue
        same_chain = atoms["chain"][i] == atoms["chain"][j]
        if same_chain and abs(ri - rj) == 1 and (ni in BACKBONE or nj in BACKBONE):
            continue
        clashes.append((float(np.linalg.norm(xyz[i] - xyz[j])), i, j))
    clashes.sort()
    for dist, i, j in clashes[:max_findings_per_category]:
        _finding(findings, xyz, "clash", "action" if dist < SEVERE_CLASH else "review",
                 f"Overlap {dist:.2f} A: {_atom_label(atoms, i)} / {_atom_label(atoms, j)}",
                 "Non-bonded heavy atoms closer than 2.2 A. Resolve before parameterisation; "
                 "a clean minimisation does not prove the model is right.",
                 [i, j], "III.1, III.9, IV.6", "[I]")

    # ---- metals: occupied sites and empty Cys/His clusters
    metal_atoms = [i for i in range(parsed["n_atoms"])
                   if atoms["resname"][i] in STRUCTURAL_METALS and atoms["element"][i] in STRUCTURAL_METALS | {"FE", "ZN"}]
    donors = np.array([i for i in range(parsed["n_atoms"]) if atoms["element"][i] in ("N", "O", "S")], dtype=int)
    for m in metal_atoms:
        d = np.linalg.norm(xyz[donors] - xyz[m], axis=1) if len(donors) else np.array([])
        lig = [int(donors[k]) for k in np.flatnonzero(d < METAL_LIGAND_CUTOFF) if res_of[donors[k]] != res_of[m]]
        names = ", ".join(_atom_label(atoms, i) for i in lig) or "none within 2.8 A"
        _finding(findings, xyz, "metal", "review", f"Metal {_atom_label(atoms, m)} ({len(lig)} ligands)",
                 f"Coordinating atoms: {names}. Needs a deliberate metal model (bonded/nonbonded) and "
                 "matching ligand protonation (e.g. CYM).", [m] + lig, "III.8, V.3", "[G] (outside the three articles)")
    site_atoms = [i for i in range(parsed["n_atoms"])
                  if (atoms["resname"][i] in ("CYS", "CYM", "CYX") and atoms["name"][i] == "SG")
                  or (atoms["resname"][i] in ("HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP") and atoms["name"][i] in ("ND1", "NE2"))]
    if site_atoms:
        site_atoms = np.array(site_atoms)
        clusters = []
        for i in site_atoms:
            near = site_atoms[np.linalg.norm(xyz[site_atoms] - xyz[i], axis=1) < 5.0]
            residues_near = {res_of[k] for k in near}
            if len(residues_near) >= 3:
                clusters.append(frozenset(residues_near))
        merged: list[set] = []
        for c in set(clusters):
            c = set(c)
            for m in [m for m in merged if len(m & c) >= 2]:
                c |= m
                merged.remove(m)
            merged.append(c)
        maximal = [frozenset(c) for c in merged]
        disulfide_pairs = set()
        for i in site_atoms:
            for j in site_atoms:
                if i < j and atoms["name"][i] == atoms["name"][j] == "SG" and np.linalg.norm(xyz[i] - xyz[j]) < 2.5:
                    disulfide_pairs |= {res_of[i], res_of[j]}
        for cluster in sorted(maximal, key=lambda c: min(c)):
            idx = [int(k) for k in site_atoms if res_of[k] in cluster]
            centroid = xyz[idx].mean(axis=0)
            occupied = any(np.linalg.norm(xyz[m] - centroid) < 3.5 for m in metal_atoms)
            if occupied or len(cluster & disulfide_pairs) >= 2:
                continue
            members = ", ".join(_label(residues[k]) for k in sorted(cluster))
            has_cys = any(residues[k]["resname"] in ("CYS", "CYM", "CYX") for k in cluster)
            _finding(findings, xyz, "empty_metal_site", "action" if has_cys else "review",
                     f"Possible metal site without metal: {members}",
                     "Cys/His side chains converge as in a Zn site but no metal is modelled (common in AlphaFold "
                     "models). Confirm against UniProt, then add the ion and set CYM/HIS states; a tool that leaves "
                     "neutral thiols here still parameterises without error.",
                     idx, "III.8, V.3", "[G]; silent valid-but-unintended systems: [D] Braun §4.3.1 p.11")

    # ---- disulfides
    sg = np.array([i for i in range(parsed["n_atoms"]) if atoms["name"][i] == "SG"
                   and atoms["resname"][i] in ("CYS", "CYX", "CYM")], dtype=int)
    disulfides = []
    for a_i, i in enumerate(sg):
        for j in sg[a_i + 1:]:
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            if d < 2.5:
                disulfides.append((_atom_label(atoms, i), _atom_label(atoms, j), round(d, 2)))
                _finding(findings, xyz, "disulfide", "info", f"Disulfide {_label(residues[res_of[i]])}-{_label(residues[res_of[j]])}",
                         f"SG-SG {d:.2f} A. Confirm it is expected for this protein's compartment (CYX).",
                         [int(i), int(j)], "III.6", "[D] Hahn Fig.9 p.14 lists S-S bridges; verification [I]")

    # ---- per-residue confidence
    per_residue = []
    for r in polymer_residues:
        ca = [i for i in r["atoms"] if atoms["name"][i] in ("CA", "C4'", "P")]
        i0 = ca[0] if ca else r["atoms"][0]
        per_residue.append({"chain": r["chain"].strip() or "_", "resseq": r["resseq"], "resname": r["resname"],
                            "value": round(float(b[i0]), 2), "atom": int(i0)})
    confidence: dict = {"kind": "plddt" if is_alphafold else "bfactor", "per_residue": per_residue}
    values = np.array([p["value"] for p in per_residue]) if per_residue else np.array([])
    if is_alphafold and len(values):
        confidence["bins"] = {"very_high_>90": int(np.sum(values > 90)), "confident_70-90": int(np.sum((values > 70) & (values <= 90))),
                              "low_50-70": int(np.sum((values > 50) & (values <= 70))), "very_low_<=50": int(np.sum(values <= 50))}
        segs, start = [], None
        for k, v in enumerate(list(values) + [-1]):
            if v >= 70 and start is None:
                start = k
            if v < 70 and start is not None:
                if k - start >= 8:
                    segs.append({"chain": per_residue[start]["chain"], "first": per_residue[start]["resseq"],
                                 "last": per_residue[k - 1]["resseq"], "length": k - start,
                                 "mean": round(float(values[start:k].mean()), 1)})
                start = None
        confidence["confident_segments"] = segs
        low = [p for p in per_residue if p["value"] <= 50]
        if low:
            _finding(findings, xyz, "low_confidence", "action",
                     f"{len(low)} residues with pLDDT <= 50",
                     "Very low confidence regions are usually disordered; trim them (and cap new ends) before MD. "
                     "ML models need additional validation before use as benchmark input.",
                     [p["atom"] for p in low], "I.1, II.1, III.2", "[D] Hahn §4.4 p.6 (ML models); trimming [I]")
    elif len(values):
        confidence["stats"] = {"mean": round(float(values.mean()), 2), "p95": round(float(np.percentile(values, 95)), 2),
                               "max": round(float(values.max()), 2)}
        if values.max() > 0:
            hi = [p for p in per_residue if p["value"] > np.percentile(values, 95) and p["value"] > 2 * values.mean()]
            if hi:
                _finding(findings, xyz, "high_bfactor", "info", f"{len(hi)} residues with high B-factor",
                         "Positions are poorly defined; weigh interactions involving them accordingly. "
                         "(B-factors are not discussed in Hahn et al.)", [p["atom"] for p in hi], "II.8", "[G]")

    # ---- global experimental flags
    if header["method"] and "X-RAY" not in header["method"].upper() and "NEUTRON" not in header["method"].upper():
        warnings.append(f"Method is {header['method']}: Hahn et al. do not recommend non-X-ray structures as benchmark "
                        "input without additional validation [D, Hahn §4.4 p.6].")
    cell = header["cell"]
    if cell and min(cell[:3]) <= 2.0:
        warnings.append("CRYST1 is a placeholder (cell <= 2 A); not treated as periodic.")
    if parsed["models"] > 1:
        warnings.append(f"{parsed['models']} models; only the first is analysed.")
    if parsed["missing_465"]:
        per = Counter(c for c, _, _ in parsed["missing_465"])
        warnings.append("REMARK 465 lists unmodelled residues: " + ", ".join(f"{c.strip() or '_'}:{n}" for c, n in sorted(per.items())))
    if is_alphafold:
        warnings.append("AlphaFold model: B-factor column holds pLDDT (confidence), not displacement.")

    severity_rank = {"action": 0, "review": 1, "info": 2}
    findings.sort(key=lambda f: (severity_rank[f["severity"]], f["category"]))
    counts = Counter(f["category"] for f in findings)
    return {
        "success": True,
        "structure_file": parsed["path"],
        "title": header["title"],
        "method": method,
        "resolution": header["resolution"],
        "atom_count": parsed["n_atoms"],
        "residue_count": len(residues),
        "water_count": waters,
        "chains": list(chains.values()),
        "het_groups": hets,
        "variant_residue_names": dict(variant_counts),
        "altloc_atoms": int(len(alt_atoms)),
        "disulfides": disulfides,
        "clash_count": len(clashes),
        "confidence": confidence,
        "finding_counts": dict(counts),
        "severity_counts": dict(Counter(f["severity"] for f in findings)),
        "findings": findings,
        "warnings": warnings,
        "note": "Triage flags what to inspect; it does not establish that a structure is correctly prepared.",
    }
