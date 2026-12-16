"""Structure checks shared by preparation and review.

Each check exists once. The preparation pipeline acts on the results (truncating
overlapping side chains, capping gaps, assigning CYX/CYM); the review triage in
``protein_spa.viz`` reports them for the viewers.

Atoms are referred to as (chain index, residue index, atom index) in model 1,
an ``AtomRef``. Callers turn a ref into gemmi objects with ``model[ci][ri][ai]``,
or into a file-order atom index with ``structure.atom_index``.
"""

from __future__ import annotations

from dataclasses import dataclass

import gemmi

from .chem import METAL_ELEMENTS, NUCLEIC, POLYMER_BACKBONE, expected_heavy, parent
from .structure import is_protein_residue

AtomRef = tuple  # (chain index, residue index, atom index)

PEPTIDE_MAX = 2.0         # Å: a longer C(i)-N(i+1) distance is a chain break
DISULFIDE_MAX = 2.5       # Å: SG-SG distance of a disulfide bond
DISULFIDE_SUSPECT = 3.0   # Å: too far for a disulfide, too close for free thiols
METAL_BOND_MAX = 2.8      # Å: metal to coordinating N/O/S


def missing_atoms(res: gemmi.Residue) -> list[str]:
    present = {a.name for a in res}
    if res.name == "MSE" and "SE" in present:
        present.add("SD")
    return [n for n in expected_heavy(res.name) if n not in present]


def full_sequence(st: gemmi.Structure, chain: gemmi.Chain) -> list[str] | None:
    """Deposited sequence (SEQRES / entity_poly_seq) of a chain, if the file has one."""
    try:
        ent = st.get_entity_of(chain.get_polymer())
    except (RuntimeError, AttributeError):
        return None
    if ent is None or not ent.full_sequence:
        return None
    return [m.split(",")[0] for m in ent.full_sequence]


@dataclass
class ChainGap:
    chain: str
    before: gemmi.Residue
    after: gemmi.Residue
    before_index: int            # residue indices within the chain
    after_index: int
    n_missing: int | None        # residues absent between them (deposited sequence, else numbering)
    names: list[str] | None      # their names, when the deposited sequence is known
    c_n: float | None            # C(before)-N(after) distance, Å


def chain_gaps(st: gemmi.Structure, chain: gemmi.Chain) -> list[ChainGap]:
    """Chain breaks and unmodelled stretches between consecutive protein residues."""
    full = full_sequence(st, chain)
    prot = [(i, r) for i, r in enumerate(chain) if is_protein_residue(r)]
    out = []
    for (ia, a), (ib, b) in zip(prot, prot[1:]):
        c, n = a.find_atom("C", "*"), b.find_atom("N", "*")
        c_n = c.pos.dist(n.pos) if c is not None and n is not None else None
        names = None
        if full and a.label_seq is not None and b.label_seq is not None:
            n_missing = b.label_seq - a.label_seq - 1
            if n_missing > 0:
                names = full[a.label_seq:b.label_seq - 1]
        else:
            n_missing = b.seqid.num - a.seqid.num - 1
        bonded = c_n is not None and c_n <= PEPTIDE_MAX
        if bonded and (names is None or n_missing <= 0):
            continue  # continuous chain (numbering jumps alone do not make a gap)
        out.append(ChainGap(chain.name, a, b, ia, ib, n_missing if n_missing > 0 else None, names, c_n))
    return out


def _is_polymer(res: gemmi.Residue) -> bool:
    """Residue that can be bonded to the one before or after it in the file."""
    return is_protein_residue(res) or res.name in NUCLEIC


def _atom_key(chain: str, res: gemmi.Residue, atom_name: str) -> tuple:
    return (chain, res.seqid.num, res.seqid.icode.strip(), atom_name)


def bonded_pairs(st: gemmi.Structure) -> set:
    """Inter-residue bonds recorded in the file (LINK/struct_conn and CONECT), as atom-key pairs."""
    pairs = set()
    for conn in st.connections:
        p1, p2 = conn.partner1, conn.partner2
        pairs.add(frozenset(((p1.chain_name, p1.res_id.seqid.num, p1.res_id.seqid.icode.strip(), p1.atom_name),
                             (p2.chain_name, p2.res_id.seqid.num, p2.res_id.seqid.icode.strip(), p2.atom_name))))
    conect = getattr(st, "conect_map", None) or {}
    if conect:
        by_serial = {a.serial: _atom_key(ch.name, r, a.name) for ch in st[0] for r in ch for a in r}
        for s1, others in conect.items():
            for s2 in others:
                if s1 in by_serial and s2 in by_serial:
                    pairs.add(frozenset((by_serial[s1], by_serial[s2])))
    return pairs


def close_contacts(st: gemmi.Structure, cutoff: float, hydrogens: bool = False) -> list[tuple]:
    """Non-bonded atom pairs closer than ``cutoff`` Å: [(distance, AtomRef, AtomRef)], closest first.

    Skipped: atoms of the same residue, bonds recorded in the file, backbone atoms of
    sequence neighbours, disulfide SG pairs, metals (coordination is not a clash),
    different alternate conformers, and hydrogens unless ``hydrogens``.
    """
    model = st[0]
    bonded = bonded_pairs(st)
    ns = gemmi.NeighborSearch(model, gemmi.UnitCell(), max(cutoff, 3.0)).populate()
    found = {}
    for ci, chain in enumerate(model):
        for ri, res in enumerate(chain):
            for ai, atom in enumerate(res):
                if (atom.is_hydrogen() and not hydrogens) or atom.element.name in METAL_ELEMENTS:
                    continue
                for mark in ns.find_atoms(atom.pos, "\0", radius=cutoff):
                    ref_b = (mark.chain_idx, mark.residue_idx, mark.atom_idx)
                    ref_a = (ci, ri, ai)
                    if ref_b[:2] == ref_a[:2] or ref_b <= ref_a:
                        continue
                    other_res = model[ref_b[0]][ref_b[1]]
                    other = other_res[ref_b[2]]
                    if (other.is_hydrogen() and not hydrogens) or other.element.name in METAL_ELEMENTS:
                        continue
                    if atom.altloc != "\0" and other.altloc != "\0" and atom.altloc != other.altloc:
                        continue
                    if (ref_b[0] == ci and abs(ref_b[1] - ri) == 1 and _is_polymer(res) and _is_polymer(other_res)
                            and (atom.name in POLYMER_BACKBONE or other.name in POLYMER_BACKBONE)):
                        continue
                    d = atom.pos.dist(other.pos)
                    if d >= cutoff or (atom.name == "SG" and other.name == "SG" and d > 1.7):
                        continue
                    if frozenset((_atom_key(chain.name, res, atom.name),
                                  _atom_key(model[ref_b[0]].name, other_res, other.name))) in bonded:
                        continue
                    found[(ref_a, ref_b)] = d
    return sorted(((d, a, b) for (a, b), d in found.items()), key=lambda x: x[0])


def disulfide_pairs(st: gemmi.Structure) -> tuple[list, list]:
    """Cysteine SG pairs: (bonds closer than 2.5 Å, suspects 2.5-3.0 Å), each [(distance, ref, ref)]."""
    model = st[0]
    sg = [((ci, ri, ai), a) for ci, ch in enumerate(model) for ri, r in enumerate(ch) if parent(r.name) == "CYS"
          for ai, a in enumerate(r) if a.name == "SG"]
    bonds, suspects = [], []
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            d = sg[i][1].pos.dist(sg[j][1].pos)
            if d < DISULFIDE_MAX:
                bonds.append((d, sg[i][0], sg[j][0]))
            elif d < DISULFIDE_SUSPECT:
                suspects.append((d, sg[i][0], sg[j][0]))
    return bonds, suspects


def metal_contacts(st: gemmi.Structure, is_metal, cutoff: float = METAL_BOND_MAX) -> dict:
    """{metal AtomRef: [(AtomRef, distance)]} for N/O/S atoms of other residues within ``cutoff``.

    ``is_metal(chain_name, residue, atom)`` decides which atoms count as metal centres.
    """
    model = st[0]
    ns = gemmi.NeighborSearch(model, gemmi.UnitCell(), max(cutoff, 3.0)).populate()
    out = {}
    for ci, ch in enumerate(model):
        for ri, r in enumerate(ch):
            for ai, a in enumerate(r):
                if not is_metal(ch.name, r, a):
                    continue
                shell = []
                for mark in ns.find_atoms(a.pos, "\0", radius=cutoff):
                    if (mark.chain_idx, mark.residue_idx) == (ci, ri):
                        continue
                    other = model[mark.chain_idx][mark.residue_idx][mark.atom_idx]
                    d = a.pos.dist(other.pos)
                    if other.element.name in ("N", "O", "S") and 0.1 < d < cutoff:
                        shell.append(((mark.chain_idx, mark.residue_idx, mark.atom_idx), d))
                out[(ci, ri, ai)] = sorted(shell, key=lambda x: x[0])
    return out


def best_altloc(occupancy: dict) -> str:
    """The alternate conformer to keep: highest mean occupancy, ties to the first label."""
    best = max(occupancy.values())
    return next(label for label in sorted(occupancy) if occupancy[label] >= best - 1e-6)


def runs(flags) -> list[tuple[int, int]]:
    """(start, stop) index ranges of consecutive true values."""
    out, start = [], None
    for i, flag in enumerate(list(flags) + [False]):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            out.append((start, i))
            start = None
    return out
