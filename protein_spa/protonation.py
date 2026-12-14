"""Protonation states of protein residues (III.6-III.8).

States are decided from PROPKA pKa values at the assay pH, overridden by
local chemistry that PROPKA does not see: disulfide bonds, metal
coordination. Wrong states "cannot correct themselves" during MD ([1]
§5.1.1), so every uncertain decision is listed for review.
"""

from __future__ import annotations

import io
import logging
from contextlib import redirect_stderr, redirect_stdout
from dataclasses import dataclass
from pathlib import Path

import gemmi
import numpy as np

from .chem import STATE_WORDS
from .structure import coords, is_protein_residue, min_distance, res_label

DISULFIDE_MAX = 2.5
DISULFIDE_SUSPECT = 3.0
METAL_BOND_MAX = 2.8


@dataclass
class ResState:
    key: tuple  # (chain, num, icode)
    resname: str
    label: str
    state: str  # target state name (AMBER style); "HIS" means neutral, tautomer chosen by the H optimiser
    pka: float | None
    dist: float
    reason: str
    forced: bool = False  # True if the H-placement step must not change it


def run_propka(pdb_path: Path) -> tuple[dict, str]:
    """Run PROPKA on a heavy-atom protein PDB; returns {(chain, num, resname): pKa} and a version string."""
    import propka
    import propka.run

    logging.getLogger("propka").setLevel(logging.ERROR)
    buf = io.StringIO()
    with redirect_stdout(buf), redirect_stderr(buf):
        mol = propka.run.single(str(pdb_path), optargs=["--quiet"], write_pka=False)
    out = {}
    for group in mol.conformations["AVR"].groups:
        if group.residue_type in ("ASP", "GLU", "HIS", "LYS", "CYS", "TYR", "ARG", "N+", "C-"):
            out[(group.atom.chain_id, int(group.atom.res_num), group.residue_type)] = float(group.pka_value)
    return out, getattr(propka, "__version__", "3")


def write_protein_heavy(st: gemmi.Structure, path: Path) -> None:
    """Protein residues only, heavy atoms, for PROPKA."""
    tmp = gemmi.Structure()
    tmp.cell = st.cell
    model = gemmi.Model("1")
    for chain in st[0]:
        new = gemmi.Chain(chain.name)
        for res in chain:
            if is_protein_residue(res):
                r = gemmi.Residue()
                r.name, r.seqid, r.het_flag = res.name, res.seqid, "A"
                for atom in res:
                    if not atom.is_hydrogen():
                        r.add_atom(atom)
                new.add_residue(r)
        if len(new):
            model.add_chain(new)
    tmp.add_model(model)
    tmp.write_pdb(str(path))


def disulfides(st: gemmi.Structure) -> tuple[list, list]:
    sg = [(ch.name, r, r.find_atom("SG", "*")) for ch in st[0] for r in ch if r.name == "CYS"]
    sg = [x for x in sg if x[2] is not None]
    bonds, suspects = [], []
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            d = sg[i][2].pos.dist(sg[j][2].pos)
            if d < DISULFIDE_MAX:
                bonds.append((sg[i][0], sg[i][1], sg[j][0], sg[j][1], d))
            elif d < DISULFIDE_SUSPECT:
                suspects.append((sg[i][0], sg[i][1], sg[j][0], sg[j][1], d))
    return bonds, suspects


def metal_ligands(st: gemmi.Structure, metal_keys: set) -> dict:
    """{(chain, num, icode): set(atom names bound to a kept metal)} for protein residues."""
    metals = [a for ch in st[0] for r in ch
              if (ch.name, r.seqid.num, r.seqid.icode.strip(), r.name) in metal_keys for a in r]
    out: dict = {}
    if not metals:
        return out
    mxyz = coords(metals)
    for ch in st[0]:
        for r in ch:
            if not is_protein_residue(r):
                continue
            for a in r:
                if a.element.name in ("N", "O", "S"):
                    if np.min(np.linalg.norm(mxyz - np.array([a.pos.x, a.pos.y, a.pos.z]), axis=1)) < METAL_BOND_MAX:
                        out.setdefault((ch.name, r.seqid.num, r.seqid.icode), set()).add(a.name)
    return out


def decide(st: gemmi.Structure, pkas: dict, ph: float, metal_keys: set, lig_xyz, margin: float,
           site_cutoff: float, log) -> dict:
    """Return {(chain, num, icode): ResState} for every titratable residue."""
    bonds, suspects = disulfides(st)
    in_ss = set()
    for c1, r1, c2, r2, d in bonds:
        in_ss.add((c1, r1.seqid.num, r1.seqid.icode))
        in_ss.add((c2, r2.seqid.num, r2.seqid.icode))
    if bonds:
        labels = [f"{res_label(c1, r1)}–{res_label(c2, r2)} ({d:.2f} Å)" for c1, r1, c2, r2, d in bonds]
        log.kept(f"{len(bonds)} disulfide bond(s): " + "; ".join(labels[:6]) +
                 ("" if len(labels) <= 6 else f" and {len(labels) - 6} more"), ("III.6",), detail=labels)
    for c1, r1, c2, r2, d in suspects:
        dd = min(min_distance(coords(r1), lig_xyz), min_distance(coords(r2), lig_xyz))
        log.review(f"{res_label(c1, r1)} and {res_label(c2, r2)} have SG atoms {d:.2f} Å apart: too far for a "
                   "disulfide, too close for free thiols; check the assignment", ("III.6",), distance=dd)
    bound = metal_ligands(st, metal_keys)
    states: dict = {}
    for ch in st[0]:
        for r in ch:
            if r.name not in ("ASP", "GLU", "HIS", "LYS", "CYS", "TYR"):
                continue
            key = (ch.name, r.seqid.num, r.seqid.icode)
            label = res_label(ch.name, r)
            d = min_distance(coords(r), lig_xyz)
            pka = pkas.get((ch.name, r.seqid.num, r.name))
            atoms_bound = bound.get(key, set())
            state, reason, forced = None, "", False
            if r.name == "CYS" and key in in_ss:
                state, reason, forced = "CYX", "disulfide bond", True
            elif r.name == "CYS" and "SG" in atoms_bound:
                state, reason, forced = "CYM", "SG coordinates a metal", True
            elif r.name == "HIS" and atoms_bound & {"ND1", "NE2"}:
                if atoms_bound >= {"ND1", "NE2"}:
                    state, reason = "HIS", "both ring nitrogens near a metal"
                    log.review(f"{label}: both ring nitrogens are near a metal; neither neutral tautomer is "
                               "obviously right", ("III.8",), distance=d)
                else:
                    state = "HIE" if "ND1" in atoms_bound else "HID"
                    reason, forced = f"{'Nδ1' if 'ND1' in atoms_bound else 'Nε2'} coordinates a metal", True
            elif r.name in ("ASP", "GLU") and atoms_bound:
                state, reason, forced = r.name, "carboxylate coordinates a metal", True
            elif pka is None:
                state, reason = {"HIS": "HIS"}.get(r.name, r.name), "no PROPKA value; standard state"
            else:
                if r.name == "ASP":
                    state = "ASH" if pka > ph else "ASP"
                elif r.name == "GLU":
                    state = "GLH" if pka > ph else "GLU"
                elif r.name == "HIS":
                    state = "HIP" if pka > ph else "HIS"
                elif r.name == "LYS":
                    state = "LYN" if pka < ph else "LYS"
                elif r.name == "CYS":
                    state = "CYM" if pka < ph else "CYS"
                elif r.name == "TYR":
                    state = "TYR"
                    if pka < ph:
                        log.review(f"{label}: PROPKA pKa {pka:.1f} is below pH {ph:g}, but ff14SB has no "
                                   "deprotonated tyrosine; kept neutral", ("III.7",), distance=d)
                reason = f"PROPKA pKa {pka:.1f} at pH {ph:g}"
                forced = state in ("ASH", "GLH", "HIP", "LYN", "CYM")
            states[key] = ResState(key, r.name, label, state, pka, d, reason, forced)
            if pka is not None and abs(pka - ph) < margin and r.name != "TYR":
                log.review(f"{label}: PROPKA pKa {pka:.1f} is within {margin:g} of pH {ph:g}, so its state "
                           f"({state if state != 'HIS' else 'neutral HIS'}) is uncertain{_near(d)}", ("III.7",),
                           distance=d)
    nondefault = [s for s in states.values() if s.state in ("ASH", "GLH", "HIP", "LYN", "CYM", "HID", "HIE")
                  and s.forced]
    for s in nondefault:
        log.changed(f"{s.label} set to {STATE_WORDS.get(s.state, s.state)}: {s.reason}{_near(s.dist)}",
                    ("III.7", "III.8") if "metal" in s.reason else ("III.7",), distance=s.dist)
    site = [s for s in states.values() if s.dist <= site_cutoff and s.resname != "TYR"]
    if site:
        labels = [f"{s.label} ({s.state if s.state != 'HIS' else 'neutral'})" for s in sorted(site, key=lambda x: x.dist)]
        log.review(f"PROPKA ran without the ligand: ionisable residues within {site_cutoff:g} Å "
                   f"({', '.join(labels)}) may be shifted by the ligand's charge", ("III.7",),
                   distance=min(s.dist for s in site))
    return states


def _near(d):
    return "" if d is None or d == float("inf") else f", {d:.1f} Å from the ligand"
