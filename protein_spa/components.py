"""Inventory of bound components and the default keep/remove decision (I.4).

Every non-polymer group in the selection is classified (ligand, cofactor,
metal, ion, water, excipient, glycan, lipid, unknown) and given a default
decision with a stated reason. Users override any decision with --keep,
--remove or --ligand; the reason then says so.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import gemmi
import numpy as np

from .chem import (AMBIGUOUS_EXCIPIENTS, COFACTORS, EXCIPIENTS, GLYCANS, ION_CHARGE,
                   LIPIDS, METAL_ELEMENTS, STRUCTURAL_METALS, WATER)
from .structure import coords, is_protein_residue, min_distance

UNKNOWN_CODES = frozenset({"UNL", "UNX", "UNK"})


@dataclass
class Component:
    chain: str
    resname: str
    num: int
    icode: str
    kind: str
    n_heavy: int
    decision: str = "keep"
    reason: str = ""
    dist: float | None = None  # Å to the nearest ligand-of-interest atom
    covalent_to: list[str] = field(default_factory=list)
    coordination: list[str] = field(default_factory=list)  # for metals
    is_ligand: bool = False

    @property
    def label(self) -> str:
        return f"{self.resname} {self.num}{self.icode} ({self.chain})"

    @property
    def key(self) -> tuple:
        return (self.chain, self.num, self.icode, self.resname)


def _kind(res: gemmi.Residue) -> str:
    name = res.name
    heavy = [a for a in res if not a.is_hydrogen()]
    if name in WATER:
        return "water"
    if name in UNKNOWN_CODES:
        return "unknown"
    if name in ION_CHARGE or (len(heavy) == 1 and heavy[0].element.name in METAL_ELEMENTS):
        return "metal" if name in STRUCTURAL_METALS else "ion"
    if name in EXCIPIENTS:
        return "excipient"
    if name in COFACTORS:
        return "cofactor"
    if name in GLYCANS:
        return "glycan"
    if name in LIPIDS:
        return "lipid"
    info = gemmi.find_tabulated_residue(name)
    if info is not None and info.is_nucleic_acid():
        return "nucleic"
    return "ligand_candidate"


def parse_ligand_spec(spec: str) -> dict:
    """'RES', 'CHAIN:RES:NUM' or 'CHAIN:NUM' -> filter dict."""
    parts = spec.split(":")
    if len(parts) == 1:
        return {"resname": parts[0].upper()}
    if len(parts) == 2:
        return {"chain": parts[0], "num": parts[1]}
    if len(parts) == 3:
        return {"chain": parts[0], "resname": parts[1].upper(), "num": parts[2]}
    raise ValueError(f"cannot parse ligand spec {spec!r}; use RES, CHAIN:RES:NUM or CHAIN:NUM")


def _matches(comp: Component, flt: dict) -> bool:
    if "resname" in flt and comp.resname != flt["resname"]:
        return False
    if "chain" in flt and comp.chain != flt["chain"]:
        return False
    if "num" in flt and f"{comp.num}{comp.icode}" != flt["num"]:
        return False
    return True


def _residues(model: gemmi.Model):
    for chain in model:
        for res in chain:
            yield chain.name, res


def inventory(st: gemmi.Structure, ligand_spec: str | None, min_ligand_atoms: int = 6) -> list[Component]:
    """Classify every non-polymer residue and mark the ligand of interest."""
    model = st[0]
    comps: list[Component] = []
    res_of: dict[tuple, gemmi.Residue] = {}
    for chain_name, res in _residues(model):
        if is_protein_residue(res):
            continue
        heavy = [a for a in res if not a.is_hydrogen()]
        if not heavy:
            continue
        comp = Component(chain_name, res.name, res.seqid.num, res.seqid.icode.strip(), _kind(res), len(heavy))
        comps.append(comp)
        res_of[comp.key] = res

    # Ligand of interest.
    candidates = [c for c in comps if c.kind == "ligand_candidate" and c.n_heavy >= min_ligand_atoms]
    if ligand_spec and ligand_spec.lower() != "none":
        flt = parse_ligand_spec(ligand_spec)
        chosen = [c for c in comps if _matches(c, flt)]
        if not chosen:
            raise ValueError(f"--ligand {ligand_spec}: no matching residue in the selected chains")
    elif ligand_spec and ligand_spec.lower() == "none":
        chosen = []
    elif candidates:
        largest = max(candidates, key=lambda c: c.n_heavy).resname
        chosen = [c for c in candidates if c.resname == largest]
    else:
        chosen = []
    for c in chosen:
        c.is_ligand = True
        c.kind = "ligand"
    for c in comps:
        if c.kind == "ligand_candidate":
            c.kind = "other_ligand" if c.n_heavy >= min_ligand_atoms else "small_molecule"

    # Distances to the ligand of interest.
    lig_xyz = coords([a for c in chosen for a in res_of[c.key] if not a.is_hydrogen()])
    if len(lig_xyz):
        for c in comps:
            c.dist = 0.0 if c.is_ligand else min_distance(coords(res_of[c.key]), lig_xyz)

    # Covalent links (LINK/struct_conn records, then a geometric fallback).
    _covalent(st, comps, res_of)
    # Metal coordination shells.
    polar = [(cn, r, a) for cn, r in _residues(model) for a in r
             if a.element.name in ("N", "O", "S") and not a.is_hydrogen()]
    if polar:
        polar_xyz = coords([a for _, _, a in polar])
        for c in comps:
            if c.kind not in ("metal", "ion"):
                continue
            pos = coords(res_of[c.key])[0]
            d = np.linalg.norm(polar_xyz - pos, axis=1)
            for idx in np.where((d < 2.8) & (d > 0.1))[0]:
                cn, r, a = polar[idx]
                if r.name in WATER:
                    c.coordination.append(f"water {r.seqid.num}")
                else:
                    c.coordination.append(f"{r.name} {r.seqid.num}{r.seqid.icode.strip()} ({cn}) {a.name}")
    return comps


def _covalent(st, comps, res_of) -> None:
    by_key = {c.key: c for c in comps}
    for conn in st.connections:
        if conn.type != gemmi.ConnectionType.Covale:
            continue
        p1, p2 = conn.partner1, conn.partner2
        k1 = (p1.chain_name, p1.res_id.seqid.num, p1.res_id.seqid.icode.strip(), p1.res_id.name)
        k2 = (p2.chain_name, p2.res_id.seqid.num, p2.res_id.seqid.icode.strip(), p2.res_id.name)
        for mine, other, pa in ((k1, k2, p2), (k2, k1, p1)):
            if mine in by_key and other not in by_key:
                by_key[mine].covalent_to.append(f"{other[3]} {other[1]}{other[2]} ({other[0]}) {pa.atom_name}")
    # Fallback: heavy atoms closer than 2.0 Å to a protein heavy atom.
    model = st[0]
    ns = gemmi.NeighborSearch(model, st.cell, 3.0).populate()
    for c in comps:
        if c.covalent_to or c.kind in ("water", "metal", "ion"):
            continue
        for atom in res_of[c.key]:
            if atom.is_hydrogen():
                continue
            for mark in ns.find_atoms(atom.pos, "\0", radius=2.0):
                if mark.image_idx != 0:
                    continue
                cra = mark.to_cra(model)
                if is_protein_residue(cra.residue) and not cra.atom.is_hydrogen():
                    label = (f"{cra.residue.name} {cra.residue.seqid.num}{cra.residue.seqid.icode.strip()} "
                             f"({cra.chain.name}) {cra.atom.name}")
                    if label not in c.covalent_to:
                        c.covalent_to.append(label)


def decide(comps: list[Component], waters: str, keep: set[str], remove: set[str],
           near_cutoff: float) -> None:
    """Assign the default keep/remove decision and the reason for each component."""
    has_ligand = any(c.is_ligand for c in comps)
    for c in comps:
        near = c.dist is not None and c.dist <= near_cutoff
        if c.kind == "ligand":
            c.decision, c.reason = "keep", "ligand of interest"
        elif c.kind == "water":
            if waters == "all":
                c.decision, c.reason = "keep", "crystallographic water"
            elif waters == "site":
                c.decision = "keep" if near else "remove"
                c.reason = f"water {'within' if near else 'beyond'} {near_cutoff:g} Å of the ligand (--waters site)"
            else:
                c.decision, c.reason = "remove", "--waters none"
        elif c.kind in ("metal", "ion"):
            c.decision = "keep"
            c.reason = ("metal bound to the structure" if len(c.coordination) >= 2 else "crystallographic ion")
        elif c.kind == "excipient":
            if c.covalent_to:
                c.decision, c.reason = "keep", "covalently attached, so not a free additive"
            else:
                c.decision, c.reason = "remove", "crystallisation additive, absent from the assay"
        elif c.kind == "cofactor":
            c.decision, c.reason = "keep", "cofactor; removing it can collapse its cavity"
        elif c.kind == "glycan":
            if has_ligand and not near:
                c.decision, c.reason = "remove", f"distal glycan, {c.dist:.0f} Å from the ligand"
            else:
                c.decision, c.reason = "keep", "glycan near the site" if has_ligand else "glycan"
        elif c.kind == "lipid":
            c.decision, c.reason = "keep", "lipid (membrane context)"
        elif c.kind == "other_ligand":
            c.decision, c.reason = "keep", "additional ligand; kept while cooperativity is unknown"
        elif c.kind == "small_molecule":
            c.decision, c.reason = "remove", f"small molecule ({c.n_heavy} heavy atoms), not a known component"
        elif c.kind == "nucleic":
            c.decision, c.reason = "keep", "nucleic acid"
        else:  # unknown
            c.decision, c.reason = "remove", "unidentified atoms or ligand without defined chemistry"
        if c.resname in keep:
            c.decision, c.reason = "keep", f"{c.reason}; kept by --keep"
        if c.resname in remove and not c.is_ligand:
            c.decision, c.reason = "remove", f"{c.reason}; removed by --remove"


def needs_flag_near_ligand(c: Component, site_cutoff: float) -> bool:
    return c.kind == "excipient" and c.dist is not None and (
        c.dist <= site_cutoff or c.resname in AMBIGUOUS_EXCIPIENTS and c.dist <= site_cutoff + 2)
