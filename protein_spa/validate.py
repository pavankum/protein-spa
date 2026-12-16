"""Checks on the prepared structure: ff14SB templates, net charge, clashes, duplicates."""

from __future__ import annotations

import io

import gemmi
import numpy as np

from .chem import METAL_ELEMENTS, PDB_UNREADABLE

HEAVY_CLASH = 2.2
H_HEAVY_CLASH = 1.6
H_POLAR_CLASH = 1.4
HH_CLASH = 1.5


def _label(res) -> str:
    return f"{res.name} {res.id}{(res.insertionCode or '').strip()} ({res.chain.id})"


def register_pdb_residues() -> None:
    """Teach OpenMM's PDB reader to bond the AMBER variant names it does not know.

    The reader builds backbone bonds from a table of residue names. Most variants survive because
    it renames them first (HID, HIE and HIP to HIS, ASH to ASP, GLH to GLU, CYX to CYS), but LYN
    and CYM are on neither list, so they are read as unknown residues with no peptide bonds: the
    chain breaks silently, and neither they nor the residue before them match a force field
    template. Giving them their parent's bond list is what lets the file keep the AMBER name,
    which tleap needs to read the state off. The atoms are untouched, so the neutral template
    still matches — force fields match on the atom and bond graph, not on the name.

    Only the checks here need this: the parametrization path writes its PDB through
    ``parametrize._pdb_names``, which maps every variant to its parent first.

    Process-wide, like OpenMM's own ``Topology.loadBondDefinitions``, and additive: it only names
    residues OpenMM has no definition for.
    """
    from openmm.app import Topology

    Topology().createStandardBonds()  # loads the standard table if nothing has yet
    for name, parent in PDB_UNREADABLE.items():
        Topology._standardBonds.setdefault(name, Topology._standardBonds[parent])


def ff14sb_check(text: str, expected: set) -> dict:
    """Match every residue to ff14SB/TIP3P templates; residue names in ``expected`` may fail."""
    import openmm
    from openmm import app, unit

    register_pdb_residues()
    ff = app.ForceField("amber14/protein.ff14SB.xml", "amber14/tip3p.xml")
    pdb = app.PDBFile(io.StringIO(text))
    unmatched = ff.getUnmatchedResidues(pdb.topology)
    unexpected = [_label(r) for r in unmatched if r.name not in expected]
    skipped = sorted({r.name for r in unmatched if r.name in expected})
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.delete(unmatched)
    result = {"unexpected": unexpected, "skipped": skipped, "ok": False, "charge": None,
              "n_atoms": modeller.topology.getNumAtoms(), "error": ""}
    try:
        system = ff.createSystem(modeller.topology, nonbondedMethod=app.NoCutoff, constraints=None,
                                 rigidWater=False)
    except Exception as exc:  # OpenMM raises ValueError/Exception with a template message
        result["error"] = str(exc).splitlines()[0][:300]
        return result
    nb = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    q = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
            for i in range(nb.getNumParticles()))
    result["charge"] = round(q, 3)
    result["ok"] = not unexpected
    return result


def clashes(text: str, lig_xyz: np.ndarray) -> list[dict]:
    """Non-bonded atom pairs (more than three bonds apart) that overlap severely."""
    from openmm import app

    register_pdb_residues()  # an unbonded residue would make its own backbone look like a clash
    pdb = app.PDBFile(io.StringIO(text))
    atoms = list(pdb.topology.atoms())
    adj: list[set] = [set() for _ in atoms]
    for b in pdb.topology.bonds():
        adj[b[0].index].add(b[1].index)
        adj[b[1].index].add(b[0].index)
    st = gemmi.read_pdb_string(text, split_chain_on_ter=True)
    model = st[0]
    index = {}
    k = 0
    for ci, ch in enumerate(model):
        for ri, r in enumerate(ch):
            for ai, a in enumerate(r):
                if k >= len(atoms) or atoms[k].name != a.name:
                    return []  # orders disagree; skip rather than report nonsense
                index[(ci, ri, ai)] = k
                k += 1
    ns = gemmi.NeighborSearch(model, gemmi.UnitCell(), 2.5).populate()

    def within3(i, j):
        if j in adj[i]:
            return True
        n2 = set().union(*(adj[x] for x in adj[i])) if adj[i] else set()
        if j in n2:
            return True
        return any(j in adj[x] for x in n2)

    found = []
    for ci, ch in enumerate(model):
        for ri, r in enumerate(ch):
            for ai, a in enumerate(r):
                i = index[(ci, ri, ai)]
                for mark in ns.find_atoms(a.pos, "\0", radius=HEAVY_CLASH):
                    j = index.get((mark.chain_idx, mark.residue_idx, mark.atom_idx))
                    if j is None or j <= i or within3(i, j):
                        continue
                    b = model[mark.chain_idx][mark.residue_idx][mark.atom_idx]
                    if a.element.name in METAL_ELEMENTS or b.element.name in METAL_ELEMENTS:
                        continue
                    d = a.pos.dist(b.pos)
                    ha, hb = a.is_hydrogen(), b.is_hydrogen()
                    if ha and hb:
                        limit = HH_CLASH
                    elif ha or hb:
                        h, other = (i, j) if ha else (j, i)
                        polar = any(atoms[x].element is not None and atoms[x].element.symbol in ("N", "O")
                                    for x in adj[h])
                        acceptor = atoms[other].element is not None and atoms[other].element.symbol in ("N", "O")
                        limit = H_POLAR_CLASH if (polar and acceptor) else H_HEAVY_CLASH
                    else:
                        limit = HEAVY_CLASH
                    if d >= limit:
                        continue
                    mid = np.array([(a.pos.x + b.pos.x) / 2, (a.pos.y + b.pos.y) / 2, (a.pos.z + b.pos.z) / 2])
                    dl = float(np.min(np.linalg.norm(lig_xyz - mid, axis=1))) if len(lig_xyz) else None
                    found.append({"a": f"{_label(atoms[i].residue)} {a.name}",
                                  "b": f"{_label(atoms[j].residue)} {b.name}",
                                  "distance": round(d, 2), "ligand_distance": dl,
                                  "heavy": not (ha or hb)})
    found.sort(key=lambda c: c["distance"])
    return found


def duplicates(st: gemmi.Structure) -> list[str]:
    seen, dup = set(), []
    for ch in st[0]:
        for r in ch:
            for a in r:
                key = (ch.name, r.seqid.num, r.seqid.icode, r.name, a.name)
                if key in seen:
                    dup.append(f"{r.name} {r.seqid.num} ({ch.name}) {a.name}")
                seen.add(key)
    return dup
