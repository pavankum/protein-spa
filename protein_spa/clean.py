"""Pre-build clean-up on the selected structure (heavy atoms only).

Each function changes the structure in place and records every change in the
change log as it is made. Nothing here guesses chemistry: decisions that need
judgement are applied by a stated rule and listed under "Needs your review".
"""

from __future__ import annotations

from dataclasses import dataclass, field

import gemmi
import numpy as np

from .chem import BACKBONE, CONVERTIBLE_MODIFIED, METAL_ELEMENTS, STANDARD_AA, WATER
from .structure import coords, fmt_range, is_protein_residue, min_distance, res_label


def _near(d: float | None) -> str:
    return "" if d is None or d == float("inf") else f", {d:.1f} Å from the ligand"


def _rolled(labels: list[str], limit: int = 8) -> str:
    if len(labels) <= limit:
        return ", ".join(labels)
    return ", ".join(labels[:limit]) + f" and {len(labels) - limit} more (full list in the JSON report)"


# --------------------------------------------------------------------------

def strip_hydrogens(st: gemmi.Structure, log) -> int:
    n = sum(1 for ch in st[0] for r in ch for a in r if a.is_hydrogen())
    if n:
        st.remove_hydrogens()
        log.removed(f"{n} hydrogens present in the input; all hydrogens are placed again later", ("III.9",))
    return n


def resolve_altlocs(st: gemmi.Structure, lig_xyz: np.ndarray, site_cutoff: float, log) -> list[dict]:
    """Keep the highest-occupancy conformer of every residue (ties: first label)."""
    decisions = []
    model = st[0]
    for chain in model:
        # Microheterogeneity: two residue types modelled at the same position.
        seen: dict = {}
        drop = []
        for idx, res in enumerate(chain):
            if not is_protein_residue(res):
                continue
            key = (res.seqid.num, res.seqid.icode)
            if key in seen:
                other = seen[key]
                occ_a = np.mean([a.occ for a in chain[other]])
                occ_b = np.mean([a.occ for a in res])
                loser, winner = (other, idx) if occ_b > occ_a else (idx, other)
                drop.append(loser)
                d = min_distance(coords(chain[winner]), lig_xyz)
                log.changed(f"{res_label(chain.name, chain[winner])}: kept over {chain[loser].name}, modelled at the "
                            f"same position with lower occupancy{_near(d)}", ("III.4",), distance=d)
                if d <= site_cutoff:
                    log.review(f"{res_label(chain.name, chain[winner])}{_near(d)}: residue type is ambiguous "
                               f"(also modelled as {chain[loser].name})", ("III.4", "II.10"), distance=d)
            else:
                seen[key] = idx
        for idx in sorted(drop, reverse=True):
            del chain[idx]

        for res in chain:
            labels = sorted({a.altloc for a in res if a.altloc != "\0"})
            if not labels:
                continue
            occ = {lab: float(np.mean([a.occ for a in res if a.altloc == lab])) for lab in labels}
            best = max(occ.values())
            chosen = next(lab for lab in labels if occ[lab] >= best - 1e-6)
            d = min_distance(coords(res), lig_xyz)
            for i in reversed(range(len(res))):
                if res[i].altloc not in ("\0", chosen):
                    del res[i]
            for atom in res:
                atom.altloc = "\0"
            decisions.append({"residue": res_label(chain.name, res), "kept": chosen, "occupancy": occ,
                              "distance": None if d == float("inf") else d})
    near = [x for x in decisions if x["distance"] is not None and x["distance"] <= site_cutoff]
    far = [x for x in decisions if x not in near]
    for x in near:
        others = ", ".join(f"{k} ({v:.2f})" for k, v in x["occupancy"].items() if k != x["kept"])
        log.changed(f"{x['residue']}: conformer {x['kept']} (occupancy {x['occupancy'][x['kept']]:.2f}) kept over "
                    f"{others}{_near(x['distance'])}", ("III.4",), distance=x["distance"])
        log.review(f"{x['residue']}{_near(x['distance'])}: alternate conformer {others.split(' ')[0]} is also "
                   "supported; consider a repeat run from it", ("III.4", "II.10"), distance=x["distance"])
    if far:
        log.changed(f"Alternate locations resolved in {len(far)} residue(s) away from the site by keeping the "
                    "highest-occupancy conformer", ("III.4",), detail=[x["residue"] for x in far])
    return decisions


def convert_modified(st: gemmi.Structure, log) -> None:
    for parent_code, (parent, atom_map) in CONVERTIBLE_MODIFIED.items():
        changed = []
        for chain in st[0]:
            for res in chain:
                if res.name != parent_code:
                    continue
                res.name = parent
                res.het_flag = "A"
                for atom in res:
                    if atom.name in atom_map:
                        new_name, element = atom_map[atom.name]
                        atom.name = new_name
                        atom.element = gemmi.Element(element)
                changed.append(res_label(chain.name, res))
        if changed:
            log.changed(f"{parent_code} converted to {parent} in {len(changed)} residue(s): {_rolled(changed)}",
                        ("I.1",), detail=changed)


def flag_nonstandard_polymer(st: gemmi.Structure, lig_xyz, log) -> list[str]:
    found = []
    for chain in st[0]:
        for res in chain:
            if is_protein_residue(res) and res.name not in STANDARD_AA:
                d = min_distance(coords(res), lig_xyz)
                found.append(res_label(chain.name, res))
                log.review(f"{res_label(chain.name, res)} is a modified residue{_near(d)}: kept as deposited, "
                           "but ff14SB has no parameters for it", ("I.1", "V.3"), distance=d)
    return found


def apply_decisions(st: gemmi.Structure, comps, site_cutoff: float, log) -> None:
    """Remove components marked 'remove' and log every keep/remove decision."""
    remove = {c.key for c in comps if c.decision == "remove"}
    for chain in st[0]:
        for i in reversed(range(len(chain))):
            r = chain[i]
            if (chain.name, r.seqid.num, r.seqid.icode.strip(), r.name) in remove:
                del chain[i]
    st.remove_empty_chains()

    by_reason: dict = {}
    for c in comps:
        by_reason.setdefault((c.decision, c.kind, c.reason), []).append(c)
    for (decision, kind, reason), group in by_reason.items():
        labels = [c.label for c in sorted(group, key=lambda c: (c.dist is None, c.dist or 0))]
        if kind == "water":
            text = f"{len(group)} crystallographic water(s): {reason}"
        elif kind == "ligand":
            text = f"Ligand of interest {_rolled(labels)}"
        else:
            text = f"{_rolled(labels)}: {reason}"
        items = {"ligand": ("I.4",), "water": ("I.4", "VI.2"), "metal": ("I.4", "VI.2"), "ion": ("I.4", "VI.2"),
                 "excipient": ("I.4", "II.12"), "glycan": ("I.4",), "cofactor": ("I.4",)}.get(kind, ("I.4",))
        dmin = min((c.dist for c in group if c.dist is not None), default=None)
        if decision == "remove":
            log.removed(text, items, distance=dmin, detail=labels)
        else:
            log.kept(text, items, distance=dmin, detail=labels)

    for c in comps:
        near = c.dist is not None and c.dist <= site_cutoff
        if c.kind == "excipient" and c.decision == "remove" and near:
            log.review(f"{c.label} was removed{_near(c.dist)}: it may replace a bridging water or mark a "
                       "genuine binding site; keep it with --keep if it is in the assay", ("II.12",), distance=c.dist)
        if c.kind == "other_ligand" and c.decision == "keep":
            log.review(f"{c.label} kept as an additional ligand{_near(c.dist)}: remove it with --remove "
                       f"{c.resname} if it is not present in the assay", ("I.4",), distance=c.dist)
        if c.kind == "metal" and c.decision == "keep" and len(c.coordination) >= 2:
            log.review(f"{c.label} is coordinated by {_rolled(c.coordination, 6)}{_near(c.dist)}: check the "
                       "protonation of the coordinating residues and the metal parameters", ("III.8", "V.3"),
                       distance=c.dist)
        if c.kind in ("cofactor", "glycan", "lipid", "nucleic") and c.decision == "keep":
            log.review(f"{c.label} ({c.kind}) needs parameters outside ff14SB{_near(c.dist)}", ("V.3",),
                       distance=c.dist)
        if c.covalent_to and c.decision == "keep" and not c.is_ligand:
            log.review(f"{c.label} is covalently linked to {', '.join(c.covalent_to)}: standard preparation "
                       "treats it as a separate molecule", ("II.13", "V.3"), distance=c.dist)


# --------------------------------------------------------------------------
# Severe clashes in the deposited coordinates

def _bonded_pairs(st: gemmi.Structure) -> set:
    pairs = set()
    for conn in st.connections:
        a = (conn.partner1.chain_name, conn.partner1.res_id.seqid.num, conn.partner1.atom_name)
        b = (conn.partner2.chain_name, conn.partner2.res_id.seqid.num, conn.partner2.atom_name)
        pairs.add(frozenset((a, b)))
    return pairs


def triage_clashes(st: gemmi.Structure, lig_xyz: np.ndarray, log, severe: float = 1.2,
                   protein_cutoff: float = 2.0) -> set:
    """Resolve overlapping heavy atoms that would stop hydrogen placement.

    Protein side-chain atoms in an overlap are deleted beyond CB so the side
    chain is rebuilt; waters overlapping anything are removed. Overlaps that
    cannot be fixed this way (backbone, or ligand-ligand) are reported.
    Returns the (chain, seqnum, icode) keys of truncated residues.
    """
    model = st[0]
    bonded = _bonded_pairs(st)
    ns = gemmi.NeighborSearch(model, gemmi.UnitCell(), 3.0).populate()
    truncate: dict = {}
    drop_water: set = set()
    unresolved = []
    possible_covalent = []
    seen = set()
    for chain in model:
        for res in chain:
            for atom in res:
                if atom.is_hydrogen() or atom.element.name in METAL_ELEMENTS:
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=protein_cutoff):
                    cra = mark.to_cra(model)
                    other = cra.atom
                    if cra.residue is res or other.is_hydrogen() or other.element.name in METAL_ELEMENTS:
                        continue
                    k1 = (chain.name, res.seqid.num, res.seqid.icode, atom.name)
                    k2 = (cra.chain.name, cra.residue.seqid.num, cra.residue.seqid.icode, other.name)
                    pair = frozenset((k1, k2))
                    if pair in seen:
                        continue
                    seen.add(pair)
                    if frozenset(((k1[0], k1[1], k1[3]), (k2[0], k2[1], k2[3]))) in bonded:
                        continue
                    d = atom.pos.dist(other.pos)
                    if {atom.name, other.name} == {"C", "N"} and cra.chain.name == chain.name and d < 1.6:
                        continue  # peptide bond
                    if atom.name == "SG" and other.name == "SG" and d > 1.7:
                        continue  # disulfide
                    p1, p2 = is_protein_residue(res), is_protein_residue(cra.residue)
                    w1, w2 = res.name in WATER, cra.residue.name in WATER
                    if w1 or w2:
                        if d < protein_cutoff:
                            water = (chain.name, res) if w1 else (cra.chain.name, cra.residue)
                            partner = (cra.chain.name, cra.residue) if w1 else (chain.name, res)
                            if not (w1 and w2):
                                drop_water.add((water[0], water[1].seqid.num, water[1].seqid.icode,
                                                res_label(*partner), d))
                        continue
                    limit = protein_cutoff if (p1 and p2) else severe
                    if d >= limit:
                        if not (p1 and p2) and d < 2.1 and (p1 or p2):
                            possible_covalent.append((res_label(chain.name, res), atom.name,
                                                      res_label(cra.chain.name, cra.residue), other.name, d))
                        continue
                    fixed = False
                    for ch_name, r, a in ((chain.name, res, atom), (cra.chain.name, cra.residue, other)):
                        if is_protein_residue(r) and r.name in STANDARD_AA and a.name not in BACKBONE + ("CB", "OXT"):
                            truncate.setdefault((ch_name, r.seqid.num, r.seqid.icode), (ch_name, r, []))[2].append(
                                f"{a.name}–{(other if a is atom else atom).name} "
                                f"{(res_label(cra.chain.name, cra.residue) if a is atom else res_label(chain.name, res))}"
                                f" at {d:.2f} Å")
                            fixed = True
                    if not fixed:
                        unresolved.append((res_label(chain.name, res), atom.name,
                                           res_label(cra.chain.name, cra.residue), other.name, d))
    for key, (ch_name, res, why) in truncate.items():
        for i in reversed(range(len(res))):
            if res[i].name not in BACKBONE + ("CB", "OXT"):
                del res[i]
        d = min_distance(coords(res), lig_xyz)
        log.removed(f"Side chain of {res_label(ch_name, res)} beyond CB: severe overlap ({why[0]}); it is rebuilt "
                    f"below{_near(d)}", ("III.1",), distance=d)
    for ch_name, num, icode, partner, d in sorted(drop_water):
        chain = model[ch_name]
        for i in reversed(range(len(chain))):
            r = chain[i]
            if r.name in WATER and r.seqid.num == num and r.seqid.icode == icode:
                near_lig = min_distance(coords(r), lig_xyz) < protein_cutoff
                log.removed(f"Water {num}{icode.strip()} ({ch_name}): overlaps {partner} at {d:.2f} Å",
                            ("IV.7", "VI.2") if near_lig else ("VI.2",))
                del chain[i]
                break
    for a, an, b, bn, d in unresolved:
        log.review(f"{a} {an} overlaps {b} {bn} at {d:.2f} Å and could not be fixed automatically "
                   "(backbone or non-protein atoms)", ("III.1", "VIII.1"))
    for a, an, b, bn, d in possible_covalent[:10]:
        log.review(f"{a} {an} is {d:.2f} Å from {b} {bn} with no bond record: check for an unrecorded "
                   "covalent link", ("II.13",))
    return set(truncate)


# --------------------------------------------------------------------------
# Chain breaks, termini and loops

@dataclass
class End:
    """A residue at one side of a gap, stored by key so later edits cannot invalidate it."""
    key: tuple  # (chain, seqnum, icode)
    label: str
    dist: float  # Å to the ligand (inf if none)


@dataclass
class Gap:
    chain: str
    before: End | None  # last resolved residue before the gap (None: gap at the N-terminus)
    after: End | None   # first resolved residue after the gap (None: gap at the C-terminus)
    n_missing: int | None
    names: list[str] | None
    build: bool = False
    reason: str = ""

    @property
    def distance(self) -> float:
        return min(e.dist for e in (self.before, self.after) if e is not None)


@dataclass
class ChainEnds:
    """Which segment ends get caps, and which keep their native terminal charge."""
    cap_n: set = field(default_factory=set)  # (chain, seqnum, icode) needing an ACE before them
    cap_c: set = field(default_factory=set)  # residues needing an NME after them
    real_n: set = field(default_factory=set)
    real_c: set = field(default_factory=set)
    gaps: list = field(default_factory=list)


def _full_sequence(st: gemmi.Structure, chain: gemmi.Chain) -> list[str] | None:
    try:
        ent = st.get_entity_of(chain.get_polymer())
    except (RuntimeError, AttributeError):
        return None
    if ent is None or not ent.full_sequence:
        return None
    return [m.split(",")[0] for m in ent.full_sequence]


def analyse_ends(st: gemmi.Structure, trimmed: dict, lig_xyz, max_loop: int, can_build: bool, log) -> ChainEnds:
    """Decide, for every protein chain end and break, whether to cap or keep it."""
    ends = ChainEnds()
    no_seqres = []
    for chain in st[0]:
        prot = [r for r in chain if is_protein_residue(r)]
        if not prot:
            continue
        full = _full_sequence(st, chain)
        cut = trimmed.get(chain.name, set())

        def end(r):
            return End((chain.name, r.seqid.num, r.seqid.icode), res_label(chain.name, r),
                       min_distance(coords(r), lig_xyz))

        first, last = prot[0], prot[-1]
        if first.seqid.num - 1 in cut:
            ends.cap_n.add(end(first).key)
        elif full and first.label_seq is not None:
            if first.label_seq == 1:
                ends.real_n.add(end(first).key)
            else:
                ends.cap_n.add(end(first).key)
                ends.gaps.append(Gap(chain.name, None, end(first), first.label_seq - 1, None,
                                     reason="unresolved N-terminal residues are not built"))
        else:
            ends.real_n.add(end(first).key)
            no_seqres.append(chain.name)
        if last.seqid.num + 1 in cut:
            ends.cap_c.add(end(last).key)
        elif full and last.label_seq is not None:
            if last.label_seq == len(full):
                ends.real_c.add(end(last).key)
            else:
                ends.cap_c.add(end(last).key)
                ends.gaps.append(Gap(chain.name, end(last), None, len(full) - last.label_seq, None,
                                     reason="unresolved C-terminal residues are not built"))
        else:
            ends.real_c.add(end(last).key)
        for a, b in zip(prot, prot[1:]):
            c_atom, n_atom = a.find_atom("C", "*"), b.find_atom("N", "*")
            bonded = c_atom is not None and n_atom is not None and c_atom.pos.dist(n_atom.pos) < 2.0
            n_missing, names = None, None
            if a.label_seq is not None and b.label_seq is not None and full:
                n_missing = b.label_seq - a.label_seq - 1
                if n_missing > 0:
                    names = full[a.label_seq:b.label_seq - 1]
            if bonded and not n_missing:
                continue
            gap = Gap(chain.name, end(a), end(b), n_missing if n_missing and n_missing > 0 else None, names)
            gap.build = bool(can_build and names and 0 < len(names) <= max_loop)
            gap.reason = ("" if gap.build else f"longer than --max-loop {max_loop}" if names and len(names) > max_loop
                          else "no loop builder enabled" if names else "sequence of the gap unknown")
            if not gap.build:
                ends.cap_c.add(gap.before.key)
                ends.cap_n.add(gap.after.key)
            ends.gaps.append(gap)

    real = sorted({k[0] for k in ends.real_n | ends.real_c})
    if real:
        log.kept(f"Native terminal charges on resolved chain ends of chain(s) {', '.join(real)}", ("III.3",))
    if no_seqres:
        log.review(f"No deposited sequence for chain(s) {', '.join(sorted(set(no_seqres)))}: chain ends were "
                   "treated as true termini; cap them if residues are missing there", ("III.3", "I.1"))
    return ends


def log_caps(ends: ChainEnds, placed: set, site_cutoff: float, near_cutoff: float, log) -> None:
    """Log the caps that were actually placed; ``placed`` holds (chain, num, icode, 'N'|'C')."""
    logged = set()
    for gap in ends.gaps:
        if gap.build:
            continue
        done = [(e, side) for e, side in ((gap.before, "C"), (gap.after, "N"))
                if e is not None and e.key + (side,) in placed]
        if not done:
            continue
        logged.update(e.key + (side,) for e, side in done)
        if gap.before is None or gap.after is None:
            e, side = done[0]
            where, cap = ("N-terminal", "ACE") if side == "N" else ("C-terminal", "NME")
            log.added(f"{cap} cap on the unresolved {where} end at {e.label} ({gap.n_missing} residue(s) "
                      f"not modelled){_near(e.dist)}", ("III.3",), distance=e.dist)
        else:
            count = f"{gap.n_missing} missing residue(s)" if gap.n_missing else "a chain break"
            log.added(f"NME and ACE caps on both sides of {count} between {gap.before.label} and "
                      f"{gap.after.label} ({gap.reason}){_near(gap.distance)}", ("III.2", "III.3"),
                      distance=gap.distance)
        for e, _ in done:
            _flag_cap(e, site_cutoff, near_cutoff, log)
    other = sorted(placed - logged)
    if other:
        labels = [f"{c} {n}{i.strip()} ({'ACE' if side == 'N' else 'NME'})" for c, n, i, side in other]
        log.added(f"Caps on {len(other)} chain end(s) created by trimming: {_rolled(labels)}", ("III.3",),
                  detail=labels)
    wanted = {k + ("N",) for k in ends.cap_n} | {k + ("C",) for k in ends.cap_c}
    failed = sorted(wanted - placed)
    if failed:
        labels = [f"{c} {n}{i.strip()} ({side}-side)" for c, n, i, side in failed]
        log.review(f"{len(failed)} unresolved end(s) could not be capped and keep a terminal charge: "
                   f"{_rolled(labels)}", ("III.3",), detail=labels)


def _flag_cap(e: End, site_cutoff: float, near_cutoff: float, log) -> None:
    if e.dist <= site_cutoff:
        log.review(f"Capped end at {e.label} lies {e.dist:.1f} Å from the ligand: capped ends must not be in the "
                   "binding site; model the missing residues instead", ("III.2",), distance=e.dist)
    elif e.dist <= near_cutoff:
        log.review(f"Capped end at {e.label} is {e.dist:.1f} Å from the ligand: check it does not change the site",
                   ("III.2",), distance=e.dist)
