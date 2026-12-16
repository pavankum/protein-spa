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

from . import checks
from .structure import coords, is_protein_residue, min_distance, res_label, subset
from .util import near_text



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


def run_propka(pdb_path: Path, pka_file: Path | None = None, renumbered: dict | None = None) -> tuple[dict, str]:
    """Run PROPKA on a heavy-atom protein PDB; returns {(chain, num, icode, resname): pKa} and a version.

    ``renumbered`` maps the numbers ``write_protein_heavy`` had to change back to the real residues.
    With ``pka_file``, PROPKA's own .pka report is written there as well.
    """
    import os
    import shutil

    import propka
    import propka.run

    # PROPKA runs from the input's folder, so both paths must not depend on the working directory.
    pdb_path = Path(pdb_path).resolve()
    pka_file = Path(pka_file).resolve() if pka_file is not None else None

    logging.getLogger("propka").setLevel(logging.ERROR)
    buf = io.StringIO()
    cwd = os.getcwd()
    try:
        os.chdir(Path(pdb_path).parent)  # PROPKA writes its .pka next to the working directory
        with redirect_stdout(buf), redirect_stderr(buf):
            mol = propka.run.single(str(pdb_path), optargs=["--quiet"], write_pka=pka_file is not None)
    finally:
        os.chdir(cwd)
    if pka_file is not None:
        produced = Path(pdb_path).with_suffix(".pka")
        if produced.exists():
            Path(pka_file).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(produced, pka_file)
    out = {}
    for group in mol.conformations["AVR"].groups:
        if group.residue_type in ("ASP", "GLU", "HIS", "LYS", "CYS", "TYR", "ARG", "N+", "C-"):
            chain, num = group.atom.chain_id, int(group.atom.res_num)
            key = (renumbered or {}).get((chain, num), (chain, num, " "))
            out[key + (group.residue_type,)] = float(group.pka_value)
    return out, getattr(propka, "__version__", "3")


def write_protein_heavy(st: gemmi.Structure, path: Path) -> dict:
    """Protein residues only, heavy atoms, for PROPKA.

    PROPKA names a residue by chain and number alone, so residues that share a number within a
    chain (insertion codes: 14, 14A, 14B) would collapse onto one pKa. Each repeat is given a
    free number instead; the returned {(chain, number): (chain, number, icode)} maps them back.
    """
    out = subset(st, lambda chain, res: is_protein_residue(res), heavy_only=True)
    renumbered: dict = {}
    for chain in out[0]:
        used = {r.seqid.num for r in chain}
        seen: set = set()
        for res in chain:
            real = (chain.name, res.seqid.num, res.seqid.icode)
            if res.seqid.num in seen:
                res.seqid.num = max(used) + 1
                used.add(res.seqid.num)
            else:
                seen.add(res.seqid.num)
            res.seqid.icode = " "
            renumbered[(chain.name, res.seqid.num)] = real
    out.write_pdb(str(path))
    return renumbered


def disulfides(st: gemmi.Structure) -> tuple[list, list]:
    """SG pairs as (chain, residue, chain, residue, distance): bonds (< 2.5 Å) and suspects (2.5–3.0 Å)."""
    model = st[0]

    def row(d, a, b):
        return (model[a[0]].name, model[a[0]][a[1]], model[b[0]].name, model[b[0]][b[1]], d)

    bonds, suspects = checks.disulfide_pairs(st)
    return [row(*x) for x in bonds], [row(*x) for x in suspects]


def metal_ligands(st: gemmi.Structure, metal_keys: set) -> dict:
    """{(chain, num, icode): set(atom names bound to a kept metal)} for protein residues."""
    model = st[0]
    contacts = checks.metal_contacts(st, lambda c, r, a: (c, r.seqid.num, r.seqid.icode.strip(), r.name) in metal_keys)
    out: dict = {}
    for shell in contacts.values():
        for (ci, ri, ai), _d in shell:
            res = model[ci][ri]
            if is_protein_residue(res):
                out.setdefault((model[ci].name, res.seqid.num, res.seqid.icode), set()).add(res[ai].name)
    return out


_OVERRIDE_STATES = {"HID", "HIE", "HIP", "ASH", "ASP", "GLH", "GLU", "LYN", "LYS", "CYM", "CYS", "CYX"}


def _ref_key(ref) -> tuple:
    """Residue reference from settings: {'chain','resnum'[,'resname']} or 'A:145' / 'A:HIS:145'."""
    if isinstance(ref, dict):
        return (str(ref["chain"]), int(ref["resnum"]), str(ref.get("icode") or " "))
    from .clean import parse_residue_ref
    return parse_residue_ref(ref)


def decide(st: gemmi.Structure, pkas: dict, ph: float, metal_keys: set, lig_xyz, margin: float,
           site_cutoff: float, log, overrides=(), exclude=(), his_ambiguous: str | None = None) -> dict:
    """Return {(chain, num, icode): ResState} for every titratable residue.

    ``overrides``: residues with a state set by hand ({'chain','resnum','state'}); ``exclude``: residues kept
    in their standard state regardless of PROPKA; ``his_ambiguous``: tautomer for histidines whose pKa is
    within ``margin`` of the pH (e.g. 'HIE'), instead of leaving it to the hydrogen optimiser.
    """
    forced_states = {}
    for ov in overrides or ():
        state = str(ov.get("state") or ov.get("protonation_state") or ov.get("variant") or "").upper()
        if state not in _OVERRIDE_STATES:
            log.review(f"Protonation override {ov} has no recognised state ({', '.join(sorted(_OVERRIDE_STATES))})",
                       ("III.7",))
            continue
        forced_states[_ref_key(ov)] = state
    excluded = {_ref_key(x) for x in exclude or ()}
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
            pka = pkas.get((ch.name, r.seqid.num, r.seqid.icode, r.name))
            atoms_bound = bound.get(key, set())
            state, reason, forced = None, "", False
            if key in forced_states:
                state, reason, forced = forced_states.pop(key), "set in the settings (residue override)", True
                states[key] = ResState(key, r.name, label, state, pka, d, reason, forced)
                continue
            if key in excluded:
                default = {"HIS": "HIS"}.get(r.name, r.name)
                states[key] = ResState(key, r.name, label, default, pka, d, "excluded from titration in the settings",
                                       False)
                continue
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
            ambiguous = pka is not None and abs(pka - ph) < margin
            if ambiguous and r.name == "HIS" and his_ambiguous and not forced:
                state, forced = his_ambiguous.upper(), True
                reason = f"{reason}; ambiguous, so {state} as set in the settings"
            states[key] = ResState(key, r.name, label, state, pka, d, reason, forced)
            if ambiguous and r.name != "TYR":
                log.review(f"{label}: PROPKA pKa {pka:.1f} is within {margin:g} of pH {ph:g}, so its state "
                           f"({state if state != 'HIS' else 'neutral HIS'}) is uncertain{near_text(d)}", ("III.7",),
                           distance=d)
    for (c, n, i), state in forced_states.items():
        log.review(f"Protonation override {c}:{n}{i.strip()} → {state} matched no titratable residue", ("III.7",))
    site = [s for s in states.values() if s.dist <= site_cutoff and s.resname != "TYR"]
    if site:
        labels = [f"{s.label} ({s.state if s.state != 'HIS' else 'neutral'})" for s in sorted(site, key=lambda x: x.dist)]
        log.review(f"PROPKA ran without the ligand: ionisable residues within {site_cutoff:g} Å "
                   f"({', '.join(labels)}) may be shifted by the ligand's charge", ("III.7",),
                   distance=min(s.dist for s in site))
    return states
