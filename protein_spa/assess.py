"""Structure assessment (checklist Part II), run on the input before any change.

Numerical targets are the screening guides of Hahn et al. 2022 ([1] §4.4):
an entry that misses one is flagged for scrutiny, never rejected outright.
"""

from __future__ import annotations

import math

import gemmi
import numpy as np

from .chem import BACKBONE, SIDECHAIN_HEAVY, WATER
from .structure import coords, is_protein_residue, is_xray, min_distance, res_label

RESOLUTION_MAX = 3.5
RFREE_MAX = 0.45
GAP_MAX = 0.05
COORD_ERR_MAX = 0.7
RSCC_MIN = 0.90
OCC_MIN = 0.80
CONTACT_CUTOFF = 6.0


def _fmt(x, nd=2):
    return "n/a" if x is None else f"{x:.{nd}f}"


def assess_global(meta, checklist, log) -> dict:
    out = {"method": meta.method, "resolution": meta.resolution, "r_work": meta.r_work,
           "r_free": meta.r_free, "dpi_blow": meta.dpi_blow, "dpi_cruickshank": meta.dpi_cruickshank}
    xray = is_xray(meta)
    if meta.predicted:
        checklist.set("II.1", "REVIEW", "Predicted model: [1] does not recommend predicted models as "
                      "benchmark input without additional validation.")
        log.review("Input is a predicted model: validate it before relying on the site geometry", ("II.1",))
        for item in ("II.2", "II.3", "II.4", "II.11"):
            checklist.set(item, "N/A", "Not applicable to a predicted model.")
        return out
    if xray:
        checklist.set("II.1", "PASS", f"{meta.method.title()} structure.")
    elif meta.method:
        checklist.set("II.1", "REVIEW", f"{meta.method.title()} structure: [1] does not recommend non-X-ray "
                      "structures as benchmark input without additional validation; check the model "
                      "against the map.")
        log.review(f"{meta.method.title()} structure: check the model against the map around the site, "
                   "since crystallographic quality metrics do not apply", ("II.1",))
    else:
        checklist.set("II.1", "UNKNOWN", "Experimental method not recorded in the file.")

    if meta.resolution is None:
        checklist.set("II.2", "UNKNOWN", "Resolution not recorded.")
    elif meta.resolution < RESOLUTION_MAX:
        checklist.set("II.2", "PASS", f"{meta.resolution:.2f} Å (< {RESOLUTION_MAX} Å).")
    else:
        checklist.set("II.2", "REVIEW", f"{meta.resolution:.2f} Å, above {RESOLUTION_MAX} Å: side chains are "
                      "hard to place precisely.")
        log.review(f"Resolution {meta.resolution:.2f} Å is above {RESOLUTION_MAX} Å: side-chain positions "
                   "are poorly defined", ("II.2",))

    if not xray:
        checklist.set("II.3", "N/A", "R-factors apply to diffraction data only.")
        checklist.set("II.4", "N/A", "Diffraction-based coordinate error does not apply.")
    else:
        if meta.r_free is None:
            checklist.set("II.3", "UNKNOWN", "R-free not recorded.")
        else:
            gap = None if meta.r_work is None else meta.r_free - meta.r_work
            ok = meta.r_free < RFREE_MAX and (gap is None or gap <= GAP_MAX)
            text = f"R-free {meta.r_free:.3f}, R {_fmt(meta.r_work, 3)}, gap {_fmt(gap, 3)}."
            checklist.set("II.3", "PASS" if ok else "REVIEW",
                          text + ("" if ok else " Gap above 0.05 suggests over-fitting." if gap and gap > GAP_MAX
                                  else ""))
            if not ok:
                log.review(f"R-free {meta.r_free:.3f} with an R-free − R gap of {_fmt(gap, 3)}: possible "
                           "over-fitting or a poor model", ("II.3",))
        if meta.dpi_blow is not None:
            ce = math.sqrt(3) * meta.dpi_blow
            status = "PASS" if ce < COORD_ERR_MAX else "REVIEW"
            checklist.set("II.4", status, f"Coordinate error = √3 × Blow DPI = {ce:.2f} Å "
                          f"(Blow DPI {meta.dpi_blow:.2f} Å), compared with {COORD_ERR_MAX} Å.")
        elif meta.dpi_cruickshank is not None:
            status = "PASS" if meta.dpi_cruickshank < COORD_ERR_MAX else "REVIEW"
            checklist.set("II.4", status, f"Cruickshank DPI {meta.dpi_cruickshank:.2f} Å compared directly with "
                          f"{COORD_ERR_MAX} Å (no Blow DPI available, so √3 × Blow DPI was not computed).")
        elif meta.extra.get("esu_rfree"):
            esu = float(meta.extra["esu_rfree"])
            status = "PASS" if esu < COORD_ERR_MAX else "REVIEW"
            checklist.set("II.4", status, f"ESU based on R-free {esu:.2f} Å compared with {COORD_ERR_MAX} Å "
                          "(no DPI recorded).")
        else:
            checklist.set("II.4", "UNKNOWN", "No DPI or ESU recorded in the file.")
    checklist.set("II.5", "UNKNOWN", "Iridium class not computed by this tool.")
    if meta.temperature or meta.crystal_details:
        parts = []
        if meta.temperature:
            parts.append(f"data collected at {meta.temperature:.0f} K")
        if meta.crystal_details:
            parts.append(f"crystallised from: {meta.crystal_details[:160]}")
        checklist.set("II.15", "PASS", "Recorded: " + "; ".join(parts) + ". Alternatives not compared.")
    elif xray:
        checklist.set("II.15", "UNKNOWN", "Crystallisation conditions not recorded in the file.")
    return out


def _gaps(model: gemmi.Model, st: gemmi.Structure):
    """Yield (chain, residue_before, residue_after, n_missing or None)."""
    for chain in model:
        prot = [r for r in chain if is_protein_residue(r)]
        for a, b in zip(prot, prot[1:]):
            la, lb = a.label_seq, b.label_seq
            if la is not None and lb is not None:
                if lb - la > 1:
                    yield chain.name, a, b, lb - la - 1
                continue
            c, n = a.find_atom("C", "*"), b.find_atom("N", "*")
            if c is None or n is None or c.pos.dist(n.pos) > 2.0:
                yield chain.name, a, b, None


def missing_atoms(res: gemmi.Residue) -> list[str]:
    expected = BACKBONE + SIDECHAIN_HEAVY.get(res.name, ())
    present = {a.name for a in res}
    return [n for n in expected if n not in present]


def assess_local(st, sel, comps, meta, validation, checklist, log, site_cutoff, near_cutoff,
                 target_smiles=None, ligand_smiles=None) -> dict:
    """Binding-site criteria II.6-II.14 around the ligand of interest."""
    model = sel[0]
    ligands = [c for c in comps if c.is_ligand]
    out: dict = {"ligand": [c.label for c in ligands]}
    if not ligands:
        for item in ("II.6", "II.7", "II.9", "II.10", "II.11", "II.12", "II.13", "II.14", "IV.4", "IV.5"):
            checklist.set(item, "N/A", "No ligand of interest: site-specific criteria skipped.")
        checklist.set("II.8", "N/A", "No ligand of interest.")
        return out
    lig_keys = {c.key for c in ligands}
    lig_atoms, site_res, near_res = [], [], []
    for chain in model:
        for res in chain:
            key = (chain.name, res.seqid.num, res.seqid.icode.strip(), res.name)
            if key in lig_keys:
                lig_atoms += [(chain.name, res, a) for a in res if not a.is_hydrogen()]
    lig_xyz = coords([a for _, _, a in lig_atoms])
    for chain in model:
        for res in chain:
            if not is_protein_residue(res):
                continue
            d = min_distance(coords(res), lig_xyz)
            if d <= near_cutoff:
                near_res.append((chain.name, res, d))
                if d <= site_cutoff:
                    site_res.append((chain.name, res, d))
    out["site_residues"] = [res_label(c, r) for c, r, _ in site_res]

    # II.6 RSCC from the validation report.
    rscc = []
    if validation:
        for c in ligands:
            for rec in validation["residues"].get((c.chain, c.num, c.icode, c.resname), []):
                if "rscc" in rec:
                    rscc.append((c.label, rec["rscc"]))
    out["rscc"] = rscc
    if rscc:
        worst = min(rscc, key=lambda x: x[1])
        if worst[1] > RSCC_MIN:
            checklist.set("II.6", "PASS", "RSCC " + ", ".join(f"{lbl} {v:.2f}" for lbl, v in rscc) + " (> 0.90).")
        else:
            checklist.set("II.6", "REVIEW", f"RSCC {worst[1]:.2f} for {worst[0]} (≤ 0.90): the pose is weakly "
                          "supported by density.")
            log.review(f"Ligand {worst[0]} has RSCC {worst[1]:.2f} (≤ 0.90): the pose may not be specified "
                       "by the data", ("II.6",), distance=0.0)
    else:
        checklist.set("II.6", "UNKNOWN", "No validation report available, so RSCC was not checked.")

    # II.7 occupancy.
    partial = [(c, r, a) for c, r, a in lig_atoms if a.occ < OCC_MIN]
    site_partial = sorted({res_label(c, r) for c, r, _ in site_res for a in r if a.occ < OCC_MIN})
    if not partial and not site_partial:
        checklist.set("II.7", "PASS", f"All ligand and binding-site atoms have occupancy ≥ {OCC_MIN}.")
    else:
        msg = []
        if partial:
            msg.append(f"{len(partial)} ligand atom(s) below {OCC_MIN}")
            log.review(f"{len(partial)} ligand atom(s) have occupancy below {OCC_MIN}: a partial pose is "
                       "being treated as the only one", ("II.7",), distance=0.0)
        if site_partial:
            msg.append("site residues below 0.80: " + ", ".join(site_partial[:8]))
        checklist.set("II.7", "REVIEW", "; ".join(msg) + ".")

    # II.8 B-factors (general practice, not discussed in [1]).
    prot_b = [a.b_iso for ch in model for r in ch if is_protein_residue(r) for a in r if not a.is_hydrogen()]
    lig_b = [a.b_iso for _, _, a in lig_atoms]
    site_b = [a.b_iso for _, r, _ in site_res for a in r if not a.is_hydrogen()]
    if prot_b and lig_b and not meta.predicted:
        ratio = np.mean(lig_b) / max(np.mean(prot_b), 1e-6)
        text = (f"Mean B: ligand {np.mean(lig_b):.1f}, site {np.mean(site_b) if site_b else float('nan'):.1f}, "
                f"protein {np.mean(prot_b):.1f} Å² (general practice†).")
        checklist.set("II.8", "REVIEW" if ratio > 1.5 else "PASS", text)
        if ratio > 1.5:
            log.review(f"Ligand B-factors are {ratio:.1f}× the protein mean: its position is less certain†",
                       ("II.8",), distance=0.0)
    out["b_factors"] = {"ligand": float(np.mean(lig_b)) if lig_b else None,
                        "protein": float(np.mean(prot_b)) if prot_b else None}

    # II.9 completeness near the ligand.
    near_gaps = []
    for chain_name, a, b, n in _gaps(model, sel):
        d = min(min_distance(coords(a), lig_xyz), min_distance(coords(b), lig_xyz))
        if d <= near_cutoff:
            near_gaps.append((chain_name, a, b, n, d))
    near_missing = [(c, r, d, missing_atoms(r)) for c, r, d in near_res if missing_atoms(r)]
    out["gaps_near_ligand"] = [f"{a.seqid.num}-{b.seqid.num} ({c})" for c, a, b, _, _ in near_gaps]
    out["missing_atoms_near_ligand"] = [res_label(c, r) for c, r, _, _ in near_missing]
    if not near_gaps and not near_missing:
        checklist.set("II.9", "PASS", f"No missing residues or side-chain atoms within {near_cutoff:g} Å of the ligand.")
    else:
        parts = []
        for c, a, b, n, d in near_gaps:
            count = f"{n} residue(s)" if n else "a chain break"
            parts.append(f"{count} missing between {a.seqid.num} and {b.seqid.num} ({c})")
            log.review(f"{count.capitalize()} missing between {res_label(c, a)} and {res_label(c, b)}, "
                       f"{d:.1f} Å from the ligand: the site is incomplete in the deposited model",
                       ("II.9", "III.2"), distance=d)
        if near_missing:
            parts.append("missing side-chain atoms in " + ", ".join(res_label(c, r) for c, r, _, _ in near_missing[:8]))
        checklist.set("II.9", "REVIEW", "; ".join(parts) + ".")

    # II.10 alternate conformations near the ligand.
    alt_near = sorted({res_label(c, r) for c, r, _ in site_res if any(a.altloc != "\0" for a in r)})
    lig_alt = any(a.altloc != "\0" for _, _, a in lig_atoms)
    if not alt_near and not lig_alt:
        checklist.set("II.10", "PASS", f"No alternate conformations within {site_cutoff:g} Å of the ligand.")
    else:
        text = ("ligand has alternate positions; " if lig_alt else "") + (
            "site residues with alternates: " + ", ".join(alt_near) if alt_near else "")
        checklist.set("II.10", "REVIEW", text.strip("; ") + ".")

    # II.11 crystal contacts.
    if is_xray(meta) and st.cell.a > 1.0:
        contacts = crystal_contacts(st, sel, lig_keys)
        out["crystal_contacts"] = contacts
        if contacts:
            checklist.set("II.11", "REVIEW", "Atoms from neighbouring copies in the crystal lie within 6 Å of the "
                          "ligand: " + ", ".join(contacts[:8]) + ".")
            log.review(f"Crystal-packing contacts within 6 Å of the ligand ({', '.join(contacts[:4])}): the "
                       "neighbouring copy is not simulated and may have shaped the pose", ("II.11",), distance=0.0)
        else:
            checklist.set("II.11", "PASS", "No crystal-packing atoms within 6 Å of the ligand.")
    elif "II.11" not in checklist.items:
        checklist.set("II.11", "N/A", "Not a crystal structure.")

    # II.12 waters and additives near the ligand.
    waters_near = [c for c in comps if c.kind == "water" and c.dist is not None and c.dist <= 3.5]
    additives_near = [c for c in comps if c.kind == "excipient" and c.dist is not None and c.dist <= site_cutoff]
    out["waters_within_3.5A"] = len(waters_near)
    if additives_near:
        checklist.set("II.12", "REVIEW", "Crystallisation additive(s) near the ligand: " +
                      ", ".join(f"{c.label} at {c.dist:.1f} Å" for c in additives_near) +
                      f". {len(waters_near)} water(s) within 3.5 Å of the ligand; density support not checked.")
    else:
        checklist.set("II.12", "PASS", f"No additives within {site_cutoff:g} Å of the ligand; {len(waters_near)} "
                      "water(s) within 3.5 Å (density support not checked).")

    # II.13 covalent binding.
    cov = [(c, t) for c in ligands for t in c.covalent_to]
    if cov:
        checklist.set("II.13", "ACTION", "Ligand covalently bound: " + ", ".join(f"{c.label}–{t}" for c, t in cov)
                      + ". Standard non-covalent preparation does not represent this.")
        log.review(f"Ligand is covalently bound ({cov[0][0].label} to {cov[0][1]}): standard non-covalent "
                   "preparation and parameters do not represent it", ("II.13",), distance=0.0)
    else:
        checklist.set("II.13", "PASS", "No covalent link between the ligand and the protein.")

    # II.14 similarity to the ligand to be simulated.
    if target_smiles and ligand_smiles:
        sim = _tanimoto(target_smiles, ligand_smiles)
        if sim is None:
            checklist.set("II.14", "UNKNOWN", "Could not parse the SMILES for the similarity check.")
        else:
            out["tanimoto_2d"] = sim
            checklist.set("II.14", "REVIEW", f"2D Morgan Tanimoto {sim:.2f} between the crystal ligand and "
                          "--target-smiles. This is not the TanimotoCombo of [1], so its cutoffs do not apply.")
    else:
        checklist.set("II.14", "UNKNOWN", "No --target-smiles given, so similarity to the simulated ligand "
                      "was not checked.")
    checklist.set("II.16", "REVIEW", "This tool prepared the given entry only: record why it was chosen "
                  "over alternatives.")
    return out


def _tanimoto(a: str, b: str):
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    ma, mb = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    if ma is None or mb is None:
        return None
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return DataStructs.TanimotoSimilarity(gen.GetFingerprint(ma), gen.GetFingerprint(mb))


def crystal_contacts(st: gemmi.Structure, sel: gemmi.Structure, lig_keys: set) -> list[str]:
    """Residues of crystal neighbours (not in the prepared selection) within 6 Å of the ligand."""
    au = st[0]
    ns = gemmi.NeighborSearch(au, st.cell, CONTACT_CUTOFF).populate()
    sel_ns = gemmi.NeighborSearch(sel[0], gemmi.UnitCell(), 2.0).populate()
    found: dict[str, None] = {}
    for chain in au:
        for res in chain:
            if (chain.name, res.seqid.num, res.seqid.icode.strip(), res.name) not in lig_keys:
                continue
            for atom in res:
                if atom.is_hydrogen():
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=CONTACT_CUTOFF):
                    cra = mark.to_cra(au)
                    if cra.residue.name in WATER or cra.atom.is_hydrogen():
                        continue
                    image_pos = gemmi.Position(mark.pos)
                    if mark.image_idx == 0 and cra.chain.name == chain.name and cra.residue.seqid == res.seqid:
                        continue
                    if image_pos.dist(atom.pos) > CONTACT_CUTOFF:
                        continue
                    # Part of the prepared selection (same or symmetry-generated copy)?
                    if sel_ns.find_atoms(image_pos, "\0", radius=0.3):
                        continue
                    tag = "symmetry mate" if mark.image_idx else "another copy in the crystal"
                    found[f"{res_label(cra.chain.name, cra.residue)} of a {tag}"] = None
    return list(found)
