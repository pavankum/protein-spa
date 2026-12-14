"""ACE/NME caps for unresolved chain ends (III.3), built from internal coordinates.

Used by the open-source backend (Spruce caps with its own builder). Both
caps use ideal trans-peptide geometry; the NME follows the deposited psi
angle (read from the carbonyl oxygen) and the ACE torsion is chosen to
avoid clashes with the surroundings.
"""

from __future__ import annotations

import math

import gemmi
import numpy as np

from .structure import coords


def place(a, b, c, bond: float, angle: float, torsion: float) -> np.ndarray:
    """Natural extension reference frame: atom d bonded to c with the given geometry."""
    a, b, c = (np.asarray(x, float) for x in (a, b, c))
    bc = c - b
    bc /= np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    th, ph = math.radians(angle), math.radians(torsion)
    return c + bond * (-math.cos(th) * bc + math.sin(th) * math.cos(ph) * m + math.sin(th) * math.sin(ph) * n)


def dihedral(a, b, c, d) -> float:
    a, b, c, d = (np.asarray(x, float) for x in (a, b, c, d))
    b0, b1, b2 = a - b, c - b, d - c
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w)
    y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def _xyz(res: gemmi.Residue, name: str):
    atom = res.find_atom(name, "*")
    return None if atom is None else np.array([atom.pos.x, atom.pos.y, atom.pos.z])


def _atom(name: str, element: str, xyz) -> gemmi.Atom:
    a = gemmi.Atom()
    a.name, a.element = name, gemmi.Element(element)
    a.pos = gemmi.Position(*map(float, xyz))
    a.occ, a.b_iso = 1.0, 20.0
    return a


def _free_seqid(chain: gemmi.Chain, num: int) -> gemmi.SeqId:
    used = {(r.seqid.num, r.seqid.icode) for r in chain}
    for icode in " ABCDEFGHIJKLMNOPQRSTUVWXYZ":
        if (num, icode) not in used:
            return gemmi.SeqId(num, icode)
    raise RuntimeError(f"no free residue number near {num} in chain {chain.name}")


def nme_after(chain: gemmi.Chain, idx: int) -> gemmi.Residue | None:
    res = chain[idx]
    n, ca, c, o = (_xyz(res, x) for x in ("N", "CA", "C", "O"))
    if any(v is None for v in (n, ca, c, o)):
        return None
    oxt = res.find_atom("OXT", "*")
    if oxt is not None:
        res.remove_atom("OXT", "*")
    psi = dihedral(n, ca, c, o) + 180.0
    n_cap = place(n, ca, c, 1.335, 116.2, psi)
    ch3 = place(ca, c, n_cap, 1.449, 121.7, 180.0)
    cap = gemmi.Residue()
    cap.name, cap.het_flag = "NME", "H"
    cap.seqid = _free_seqid(chain, res.seqid.num + 1)
    cap.add_atom(_atom("N", "N", n_cap))
    cap.add_atom(_atom("CH3", "C", ch3))
    chain.add_residue(cap, idx + 1)
    return chain[idx + 1]


def ace_before(chain: gemmi.Chain, idx: int, env_xyz: np.ndarray) -> gemmi.Residue | None:
    res = chain[idx]
    n, ca, c = (_xyz(res, x) for x in ("N", "CA", "C"))
    if any(v is None for v in (n, ca, c)):
        return None
    own = coords(res)
    best, best_score = None, -1.0
    for phi in (-60.0, -90.0, -120.0, -150.0, 180.0, 60.0, 120.0, -30.0):
        c_cap = place(c, ca, n, 1.335, 121.7, phi)
        o_cap = place(ca, n, c_cap, 1.229, 122.7, 0.0)
        ch3 = place(ca, n, c_cap, 1.522, 116.2, 180.0)
        pts = np.array([c_cap, o_cap, ch3])
        if len(env_xyz):
            d = np.linalg.norm(env_xyz[:, None, :] - pts[None, :, :], axis=2)
            # Ignore the residue's own atoms, which are bonded or 1-3 neighbours.
            mask = np.ones(len(env_xyz), bool)
            for p in own:
                mask &= np.linalg.norm(env_xyz - p, axis=1) > 1e-3
            score = float(d[mask].min()) if mask.any() else 9.9
        else:
            score = 9.9
        if score > best_score:
            best, best_score = (c_cap, o_cap, ch3), score
    c_cap, o_cap, ch3 = best
    cap = gemmi.Residue()
    cap.name, cap.het_flag = "ACE", "H"
    cap.seqid = _free_seqid(chain, res.seqid.num - 1)
    cap.add_atom(_atom("C", "C", c_cap))
    cap.add_atom(_atom("O", "O", o_cap))
    cap.add_atom(_atom("CH3", "C", ch3))
    chain.add_residue(cap, idx)
    return chain[idx]


def add_caps(st: gemmi.Structure, cap_n: set, cap_c: set) -> set:
    """Add ACE before residues in ``cap_n`` and NME after residues in ``cap_c``.

    Keys are (chain, seqnum, icode). Returns the set of (chain, num, icode, 'N'|'C') capped.
    """
    placed = set()
    env = coords([a for ch in st[0] for r in ch for a in r if not a.is_hydrogen()])
    for chain in st[0]:
        # Walk backwards so insertions do not shift indices still to visit.
        for idx in reversed(range(len(chain))):
            res = chain[idx]
            key = (chain.name, res.seqid.num, res.seqid.icode)
            if key in cap_c and nme_after(chain, idx) is not None:
                placed.add(key + ("C",))
            if key in cap_n and ace_before(chain, idx, env) is not None:
                placed.add(key + ("N",))
    return placed


def detect_caps(st: gemmi.Structure) -> set:
    """Find caps bonded to protein residues: (chain, num, icode, 'N'|'C') of the capped residue."""
    found = set()
    for chain in st[0]:
        caps = [r for r in chain if r.name in ("ACE", "NME", "NMA")]
        if not caps:
            continue
        for cap in caps:
            if cap.name == "ACE":
                c = cap.find_atom("C", "*")
                for r in chain:
                    n = r.find_atom("N", "*")
                    if c is not None and n is not None and r.name not in ("ACE", "NME", "NMA") \
                            and c.pos.dist(n.pos) < 1.6:
                        found.add((chain.name, r.seqid.num, r.seqid.icode, "N"))
            else:
                n = cap.find_atom("N", "*")
                for r in chain:
                    c = r.find_atom("C", "*")
                    if c is not None and n is not None and r.name not in ("ACE", "NME", "NMA") \
                            and c.pos.dist(n.pos) < 1.6:
                        found.add((chain.name, r.seqid.num, r.seqid.icode, "C"))
    return found
