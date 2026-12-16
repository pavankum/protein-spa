"""Loading, describing and selecting the part of a structure to prepare."""

from __future__ import annotations

import gzip
from dataclasses import dataclass, field

import gemmi
import numpy as np

from .chem import CAPS, STANDARD_AA, AMBER_VARIANTS, WATER

PREDICTED_MARKERS = ("ALPHAFOLD", "COLABFOLD", "ESMFOLD", "ROSETTAFOLD", "OPENFOLD",
                     "_MA_QA_METRIC", "PREDICTED MODEL", "BOLTZ", "CHAI-1")


# --------------------------------------------------------------------------
# Residue helpers

def res_label(chain: str, res: gemmi.Residue) -> str:
    """Human-readable residue label, e.g. 'Asp 86 (A)' or 'GOL 501 (A)'."""
    name = res.name
    shown = name.title() if (name in STANDARD_AA or name in AMBER_VARIANTS) else name
    icode = res.seqid.icode.strip()
    return f"{shown} {res.seqid.num}{icode} ({chain})"


def is_protein_residue(res: gemmi.Residue) -> bool:
    """Amino-acid residue that is part of the polymer (standard or modified)."""
    if res.name in STANDARD_AA or res.name in AMBER_VARIANTS:
        return True
    info = gemmi.find_tabulated_residue(res.name)
    if res.het_flag == "H" and not (info and info.is_amino_acid()):
        return False
    return bool(info and info.is_amino_acid()) or (
        res.het_flag == "A" and res.find_atom("CA", "*") is not None
        and res.find_atom("N", "*") is not None)


def coords(atoms) -> np.ndarray:
    pts = [(a.pos.x, a.pos.y, a.pos.z) for a in atoms]
    return np.array(pts, dtype=float).reshape(-1, 3)


def min_distance(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return float("inf")
    # Chunk to keep memory bounded for large inputs.
    best = float("inf")
    for i in range(0, len(a), 2048):
        d = np.linalg.norm(a[i:i + 2048, None, :] - b[None, :, :], axis=2)
        best = min(best, float(d.min()))
    return best


def fmt_range(chain: str, first: gemmi.Residue, last: gemmi.Residue) -> str:
    if first.seqid == last.seqid:
        return f"Residue {first.seqid.num}{first.seqid.icode.strip()} ({chain})"
    return (f"Residues {first.seqid.num}{first.seqid.icode.strip()}–"
            f"{last.seqid.num}{last.seqid.icode.strip()} ({chain})")


# --------------------------------------------------------------------------
# Loading and metadata

def load(path) -> gemmi.Structure:
    st = gemmi.read_structure(str(path), merge_chain_parts=True)
    st.setup_entities()
    try:
        st.assign_label_seq_id(False)  # map residues onto SEQRES where possible
    except RuntimeError:
        pass
    return st


def _raw_header(path, limit: int = 400) -> str:
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    lines = []
    with opener(path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if i >= limit:
                break
            lines.append(line)
    return "".join(lines).upper()


def is_predicted(st: gemmi.Structure, path) -> bool:
    text = _raw_header(path)
    if any(m in text for m in PREDICTED_MARKERS):
        return True
    name = str(path).upper()
    return "AF-" in name and "-F1-MODEL" in name


@dataclass
class Metadata:
    name: str
    method: str
    resolution: float | None
    r_work: float | None
    r_free: float | None
    dpi_blow: float | None
    dpi_cruickshank: float | None
    temperature: float | None
    crystal_details: str
    title: str
    spacegroup: str
    predicted: bool
    n_models: int
    extra: dict = field(default_factory=dict)


def _num(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(x) or x <= 0 else x


CIF_EXTRAS = {
    "dpi_blow": ("_refine.pdbx_overall_SU_R_free_Blow_DPI", "_refine.pdbx_overall_SU_R_Blow_DPI"),
    "dpi_cruickshank": ("_refine.pdbx_overall_SU_R_free_Cruickshank_DPI",
                        "_refine.overall_SU_R_Cruickshank_DPI"),
    "esu_rfree": ("_refine.pdbx_overall_ESU_R_Free",),
    "temperature": ("_diffrn.ambient_temp",),
    "crystal_details": ("_exptl_crystal_grow.pdbx_details",),
    "crystal_method": ("_exptl_crystal_grow.method",),
}


def _cif_extras(path) -> dict:
    """Refinement and crystallisation items that gemmi does not map to metadata."""
    out: dict = {}
    try:
        block = gemmi.cif.read(str(path)).sole_block()
    except (RuntimeError, ValueError, IndexError):
        return out
    for key, tags in CIF_EXTRAS.items():
        for tag in tags:
            value = block.find_value(tag)
            if value not in (None, "?", "."):
                out[key] = gemmi.cif.as_string(value)
                break
    return out


def describe(st: gemmi.Structure, path, predicted: bool) -> Metadata:
    meta = st.meta
    info = dict(st.info)
    is_cif = "data_" in _raw_header(path, 5).lower()
    extras = _cif_extras(path) if is_cif else {}
    method = ", ".join(e.method for e in meta.experiments if e.method) or info.get("_exptl.method", "")
    if not method:
        for line in _raw_header(path, 50).splitlines():
            if line.startswith("EXPDTA"):
                method = line[10:].strip()
    if predicted:
        method = method or "PREDICTED MODEL"
    ref = meta.refinement[0] if meta.refinement else None
    temperature = None
    details = ""
    for crystal in meta.crystals:
        for d in crystal.diffractions:
            temperature = temperature or _num(getattr(d, "temperature", None))
        details = details or (crystal.description or "")
    dpi_blow = (_num(ref.dpi_blow_rfree) if ref else None) or _num(extras.get("dpi_blow"))
    dpi_cr = None
    if ref:
        dpi_cr = _num(ref.dpi_cruickshank_rfree) or _num(ref.dpi_cruickshank_r)
    dpi_cr = dpi_cr or _num(extras.get("dpi_cruickshank"))
    temperature = temperature or _num(extras.get("temperature"))
    details = details or extras.get("crystal_details", "")
    return Metadata(
        name=st.name or "structure",
        method=method.upper(),
        resolution=_num(st.resolution) or (_num(ref.resolution_high) if ref else None),
        r_work=_num(ref.r_work) if ref else None,
        r_free=_num(ref.r_free) if ref else None,
        dpi_blow=dpi_blow,
        dpi_cruickshank=dpi_cr,
        temperature=temperature,
        crystal_details=details.strip(),
        title=info.get("_struct.title", "").strip(),
        spacegroup=st.spacegroup_hm,
        predicted=predicted,
        n_models=len(st),
        extra={k: v for k, v in extras.items() if k in ("esu_rfree", "crystal_method")},
    )


def is_xray(meta: Metadata) -> bool:
    return "X-RAY" in meta.method or "NEUTRON" in meta.method


# --------------------------------------------------------------------------
# Selection: model, assembly, chains

def select(st: gemmi.Structure, assembly: str, chains: list[str] | None, log) -> gemmi.Structure:
    """Return a copy holding model 1, the chosen assembly and chains."""
    st = st.clone()
    if len(st) > 1:
        n = len(st)
        while len(st) > 1:
            del st[1]
        log.removed(f"Models 2–{n}: only model 1 is prepared (ensemble entry)", ("I.2",))
    au_chains = sorted({ch.name for ch in st[0]})
    if assembly != "none" and st.assemblies:
        names = [a.name for a in st.assemblies]
        chosen = names[0] if assembly == "auto" else assembly
        if chosen not in names:
            raise ValueError(f"assembly {chosen!r} not found; available: {', '.join(names)}")
        st.transform_to_assembly(chosen, gemmi.HowToNameCopiedChain.Short)
        new_chains = sorted({ch.name for ch in st[0]})
        if new_chains != au_chains:
            dropped = sorted(set(au_chains) - set(new_chains))
            added = sorted(set(new_chains) - set(au_chains))
            text = f"Biological assembly {chosen} used: chains {', '.join(new_chains)}"
            if dropped:
                log.removed(f"Chains {', '.join(dropped)}: not part of biological assembly {chosen}", ("I.2",))
            if added:
                text += f"; chains {', '.join(added)} generated by crystal symmetry"
            log.changed(text, ("I.2",))
        else:
            log.kept(f"Deposited chains {', '.join(new_chains)}, which match biological assembly {chosen}",
                     ("I.2",))
    elif assembly != "none":
        log.kept(f"Deposited chains {', '.join(au_chains)}: no biological assembly is defined in the file",
                 ("I.2",))
        log.review("No biological assembly in the input: confirm the chains form the functional unit",
                   ("I.2",))
    if chains:
        present = {ch.name for ch in st[0]}
        missing = [c for c in chains if c not in present]
        if missing:
            raise ValueError(f"chain(s) {', '.join(missing)} not found; present: {', '.join(sorted(present))}")
        dropped = sorted(present - set(chains))
        for name in dropped:
            st[0].remove_chain(name)
        if dropped:
            log.removed(f"Chains {', '.join(dropped)}: not selected (--chains {','.join(chains)})", ("I.2",))
    st.remove_empty_chains()
    shorten_chain_names(st, log)
    st.setup_entities()
    return st


# --------------------------------------------------------------------------
# Predicted models: trim low-confidence regions

def trim_low_confidence(st: gemmi.Structure, cutoff: float, log, min_internal: int = 3,
                        min_fragment: int = 5) -> dict[str, set]:
    """Remove residues whose pLDDT (B-factor column) is below ``cutoff``.

    Terminal low-confidence stretches are always removed. Internal stretches
    shorter than ``min_internal`` residues are kept (and flagged) so the chain is
    not fragmented by single dips; confident fragments shorter than
    ``min_fragment`` that end up isolated are removed too. Returns the residue
    numbers removed per chain, so that new chain ends are capped, not charged.
    """
    removed: dict[str, set] = {}
    kept_dips = 0
    for chain in st[0]:
        residues = [r for r in chain if is_protein_residue(r)]
        if not residues:
            continue
        plddt = [float(np.mean([a.b_iso for a in r])) for r in residues]
        low = [p < cutoff for p in plddt]
        n = len(residues)
        drop = [False] * n
        i = 0
        while i < n:
            if not low[i]:
                i += 1
                continue
            j = i
            while j < n and low[j]:
                j += 1
            terminal = i == 0 or j == n
            if terminal or (j - i) >= min_internal:
                for k in range(i, j):
                    drop[k] = True
            else:
                kept_dips += 1
            i = j
        # Remove short confident islands left between removed stretches.
        i = 0
        while i < n:
            if drop[i]:
                i += 1
                continue
            j = i
            while j < n and not drop[j]:
                j += 1
            if (j - i) < min_fragment and (i > 0 or j < n) and any(drop):
                for k in range(i, j):
                    drop[k] = True
            i = j
        # Log contiguous removed stretches.
        i = 0
        stretches = []
        while i < n:
            if not drop[i]:
                i += 1
                continue
            j = i
            while j < n and drop[j]:
                j += 1
            stretches.append((i, j))
            i = j
        for i, j in stretches:
            mean = float(np.mean(plddt[i:j]))
            log.removed(f"{fmt_range(chain.name, residues[i], residues[j - 1])}: mean pLDDT {mean:.0f}, "
                        f"below the cutoff of {cutoff:.0f}", ("II.1", "III.2"))
        gone = {residues[k].seqid.num for k in range(n) if drop[k]}
        if gone:
            removed[chain.name] = gone
            for idx in reversed(range(len(chain))):
                if chain[idx].seqid.num in gone and is_protein_residue(chain[idx]):
                    del chain[idx]
    if kept_dips:
        log.review(f"{kept_dips} short internal stretch(es) below pLDDT {cutoff:.0f} kept to avoid "
                   "fragmenting the chain; check them if they line the site", ("II.1",))
    st.remove_empty_chains()
    return removed


def pdb_aliases(st: gemmi.Structure) -> dict:
    """3-character aliases for residue names that the PDB format cannot hold (e.g. 5-character CCD codes)."""
    names = sorted({r.name for ch in st[0] for r in ch if len(r.name) > 3})
    used = {r.name for ch in st[0] for r in ch}
    out = {}
    pool = (f"L{a}{b}" for a in "0123456789" for b in "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    for name in names:
        alias = next(p for p in pool if p not in used)
        used.add(alias)
        out[name] = alias
    return out


# Chain names usable in PDB format, which has one column for the chain.
PDB_CHAIN_NAMES = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"


def shorten_chain_names(st: gemmi.Structure, log) -> dict:
    """Rename chains whose name is longer than one character, and return {old: new}.

    Everything downstream (Spruce, PDBFixer, PROPKA, the output files) exchanges structures as PDB
    text, which has a single chain column: a two-character name such as ``AB`` silently became ``B``,
    and could merge with a real chain ``B``. Renaming here, before anything else reads the chains,
    keeps the whole run and its outputs consistent.
    """
    long_names = [ch.name for ch in st[0] if len(ch.name) > 1]
    if not long_names:
        return {}
    used = {ch.name for ch in st[0] if len(ch.name) == 1}
    mapping = {}
    for name in long_names:
        new = next((c for c in PDB_CHAIN_NAMES if c not in used), None)
        if new is None:
            raise ValueError(f"chain {name!r} cannot be renamed: all {len(PDB_CHAIN_NAMES)} one-character chain "
                             "names are taken, and the preparation tools exchange structures in PDB format, "
                             "which has one chain column. Select fewer chains with --chains.")
        used.add(new)
        mapping[name] = new
    for ch in st[0]:
        if ch.name in mapping:
            ch.name = mapping[ch.name]
    pairs = ", ".join(f"{old} → {new}" for old, new in mapping.items())
    log.changed(f"Chain(s) renamed ({pairs}): the preparation tools exchange structures in PDB format, which "
                "has one chain column. Every output file uses the new names", ("I.2", "V.5"))
    log.review(f"Chain names changed ({pairs}) to fit the PDB format: map them back before comparing the "
               "prepared files with the deposited entry", ("I.2", "V.5"))
    return mapping


def rename_residues(st: gemmi.Structure, mapping: dict) -> None:
    if not mapping:
        return
    for ch in st[0]:
        for r in ch:
            if r.name in mapping:
                r.name = mapping[r.name]


def protein_residue_count(st: gemmi.Structure) -> int:
    return sum(1 for ch in st[0] for r in ch if is_protein_residue(r) or r.name in CAPS)


def count_waters(st: gemmi.Structure) -> int:
    return sum(1 for ch in st[0] for r in ch if r.name in WATER)


def heavy_atom_count(st: gemmi.Structure) -> int:
    return sum(1 for ch in st[0] for r in ch for a in r if not a.is_hydrogen())


def subset(st: gemmi.Structure, keep, heavy_only: bool = False) -> gemmi.Structure:
    """Copy of ``st`` holding the residues for which ``keep(chain_name, residue)`` is true.

    With ``heavy_only`` the copies carry no hydrogens (and are marked as polymer atoms).
    """
    out = gemmi.Structure()
    out.cell, out.spacegroup_hm = st.cell, st.spacegroup_hm
    model = gemmi.Model("1")
    for chain in st[0]:
        new = gemmi.Chain(chain.name)
        for res in chain:
            if not keep(chain.name, res):
                continue
            if heavy_only:
                copy = gemmi.Residue()
                copy.name, copy.seqid, copy.het_flag = res.name, res.seqid, "A"
                for atom in res:
                    if not atom.is_hydrogen():
                        copy.add_atom(atom)
                res = copy
            new.add_residue(res)
        if len(new):
            model.add_chain(new)
    out.add_model(model)
    return out


def make_atom(name: str, element: str, xyz, b_iso: float = 20.0) -> gemmi.Atom:
    """A new atom at ``xyz`` (Å), full occupancy, with the given B-factor."""
    a = gemmi.Atom()
    a.name, a.element = name, gemmi.Element(element)
    a.pos = gemmi.Position(*map(float, xyz))
    a.occ, a.b_iso = 1.0, b_iso
    return a
