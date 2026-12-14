"""Open-source backend (PDBFixer + OpenMM) and the shared loop builder."""

from __future__ import annotations

import io

import gemmi
import numpy as np

from .caps import add_caps as _add_caps
from .chem import CAPS, WATER
from .structure import is_protein_residue

# Variant names understood by openmm.app.Modeller.addHydrogens.
_DEFAULT_VARIANT = {"ASP": "ASP", "GLU": "GLU", "LYS": "LYS", "CYS": "CYS"}


def subset(st: gemmi.Structure, keep) -> gemmi.Structure:
    """Copy of ``st`` holding only residues for which keep(chain_name, residue) is true."""
    out = gemmi.Structure()
    out.cell, out.spacegroup_hm = st.cell, st.spacegroup_hm
    model = gemmi.Model("1")
    for chain in st[0]:
        new = gemmi.Chain(chain.name)
        for res in chain:
            if keep(chain.name, res):
                new.add_residue(res)
        if len(new):
            model.add_chain(new)
    out.add_model(model)
    return out


def _pdbfixer(text: str):
    from pdbfixer import PDBFixer
    return PDBFixer(pdbfile=io.StringIO(text))


def _atom(name: str, element: str, xyz_nm) -> gemmi.Atom:
    a = gemmi.Atom()
    a.name = name
    a.element = gemmi.Element(element)
    a.pos = gemmi.Position(*(10.0 * float(v) for v in xyz_nm))
    a.occ, a.b_iso = 1.0, 0.0
    return a


LOOP_ATTEMPTS = 3
_BONDS = {("N", "CA"): 1.46, ("CA", "C"): 1.52, ("C", "O"): 1.23, ("CA", "CB"): 1.53}


def _xyz(atoms: dict, name: str):
    return atoms.get(name)


def _chirality_sign(atoms: dict):
    n, ca, c, cb = (atoms.get(x) for x in ("N", "CA", "C", "CB"))
    if any(v is None for v in (n, ca, c, cb)):
        return None
    return float(np.sign(np.dot(n - ca, np.cross(c - ca, cb - ca))))


def _loop_problems(built: list, before: dict, after: dict, env: np.ndarray, l_sign: float | None) -> list[str]:
    """Geometry checks on a built loop; ``built`` is a list of (name, {atom: xyz})."""
    problems = []
    for name, atoms in built:
        for (a, b), ideal in _BONDS.items():
            if a in atoms and b in atoms and abs(np.linalg.norm(atoms[a] - atoms[b]) - ideal) > 0.15:
                problems.append(f"{name} {a}-{b} bond {np.linalg.norm(atoms[a] - atoms[b]):.2f} Å")
        if "N" in atoms and "O" in atoms and np.linalg.norm(atoms["N"] - atoms["O"]) < 2.2:
            problems.append(f"{name} N and O collapsed")
        sign = _chirality_sign(atoms)
        if l_sign is not None and sign is not None and sign != l_sign:
            problems.append(f"{name} has D chirality")
    chain = [before] + [atoms for _, atoms in built] + [after]
    for x, y in zip(chain, chain[1:]):
        if "C" in x and "N" in y and abs(np.linalg.norm(x["C"] - y["N"]) - 1.33) > 0.2:
            problems.append(f"peptide bond {np.linalg.norm(x['C'] - y['N']):.2f} Å")
    pts = [(i, p) for i, (_, atoms) in enumerate(built) for p in atoms.values()]
    if len(env) and pts:
        xyz = np.array([p for _, p in pts])
        d = np.linalg.norm(xyz[:, None, :] - env[None, :, :], axis=2)
        if d.min() < 2.2:
            problems.append(f"clash with existing atoms at {d.min():.2f} Å")
    for i, p in pts:
        for j, q in pts:
            if j > i + 1 and np.linalg.norm(p - q) < 2.2:
                problems.append("loop folds onto itself")
                break
        else:
            continue
        break
    return problems


def build_loops(st: gemmi.Structure, gaps: list, log) -> list:
    """Build gaps marked ``build`` with PDBFixer, keeping only loops with sound geometry.

    A loop that fails the checks (bond lengths, collapsed residues, chirality,
    clashes) is retried with another random seed, then left unbuilt; the
    caller caps both ends instead. Returns the gaps that were not built.
    """
    todo = [g for g in gaps if g.build]
    if not todo:
        return []
    l_signs = [_chirality_sign({a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in r})
               for ch in st[0] for r in ch if is_protein_residue(r) and r.name != "GLY"]
    l_signs = [x for x in l_signs if x]
    l_sign = float(np.sign(np.sum(l_signs))) if l_signs else None
    env_all = np.array([[a.pos.x, a.pos.y, a.pos.z] for ch in st[0] for r in ch for a in r
                        if not a.is_hydrogen()]).reshape(-1, 3)
    pending = list(todo)
    reasons: dict = {}
    for attempt in range(LOOP_ATTEMPTS):
        if not pending:
            break
        accepted, rejected = _build_once(st, pending, env_all, l_sign, seed=attempt, reasons=reasons)
        for g in accepted:
            near = "" if g.distance == float("inf") else f", {g.distance:.1f} Å from the ligand"
            log.added(f"Loop of {len(g.names)} residue(s) between {g.before.label} and {g.after.label} built with "
                      f"PDBFixer{near}", ("III.2",), distance=g.distance)
        pending = rejected
    for g in pending:
        g.build = False
        g.reason = f"PDBFixer loop failed geometry checks ({reasons.get(id(g), 'not built')})"
    built_gaps = [g for g in todo if g.build]
    if built_gaps:
        log.review(f"{len(built_gaps)} loop(s) were built without a template (PDBFixer): they passed bond, "
                   "chirality and clash checks, but their conformations are initial guesses; inspect any that "
                   "line the site", ("III.2",), distance=min(g.distance for g in built_gaps))
    return pending


def _build_once(st, gaps, env_all, l_sign, seed, reasons):
    prot = subset(st, lambda c, r: is_protein_residue(r))
    chains = [ch.name for ch in prot[0]]
    fixer = _pdbfixer(prot.make_pdb_string(gemmi.PdbWriteOptions(minimal=True)))
    top_chains = [c for c in fixer.topology.chains() if len(list(c.residues()))]
    if len(top_chains) != len(chains):
        for g in gaps:
            reasons[id(g)] = "chain mismatch"
        return [], list(gaps)
    missing, usable = {}, []
    for g in gaps:
        ci = chains.index(g.chain)
        residues = list(top_chains[ci].residues())
        idx = next((i for i, r in enumerate(residues)
                    if (int(r.id), (r.insertionCode or " ")) == (g.after.key[1], g.after.key[2] or " ")), None)
        if idx is None:
            reasons[id(g)] = "flanking residue not found"
            continue
        missing[(top_chains[ci].index, idx)] = list(g.names)
        usable.append(g)
    fixer.missingResidues = missing
    fixer.missingAtoms, fixer.missingTerminals = {}, {}
    try:
        fixer.addMissingAtoms(seed=seed)
    except Exception as exc:  # PDBFixer raises plain Exceptions
        for g in usable:
            reasons[id(g)] = f"PDBFixer error: {str(exc).splitlines()[0][:80]}"
        return [], list(gaps)
    positions = np.array(fixer.positions.value_in_unit(fixer.positions.unit)) * 10.0
    new_chains = [c for c in fixer.topology.chains() if len(list(c.residues()))]
    accepted, rejected = [], [g for g in gaps if g not in usable]
    for g in usable:
        ci = chains.index(g.chain)
        new_res = list(new_chains[ci].residues())
        start = next((i for i, r in enumerate(new_res)
                      if (int(r.id), (r.insertionCode or " ")) == (g.before.key[1], g.before.key[2] or " ")), None)
        built = new_res[start + 1:start + 1 + len(g.names)] if start is not None else []
        if [r.name for r in built] != list(g.names):
            reasons[id(g)] = "unexpected residues"
            rejected.append(g)
            continue
        atoms = [(f"{r.name} {r.id}", {a.name: positions[a.index] for a in r.atoms()}) for r in built]
        before = {a.name: positions[a.index] for a in new_res[start].atoms()}
        after = {a.name: positions[a.index] for a in new_res[start + 1 + len(g.names)].atoms()}
        # Environment: everything except the two flanking residues.
        flank = np.array(list(before.values()) + list(after.values()))
        if len(env_all):
            far = np.min(np.linalg.norm(env_all[:, None, :] - flank[None, :, :], axis=2), axis=1) > 0.01
            env = env_all[far]
        else:
            env = env_all
        problems = _loop_problems(atoms, before, after, env, l_sign)
        if problems:
            reasons[id(g)] = "; ".join(problems[:2])
            rejected.append(g)
            continue
        _insert(st, g, built, positions)
        accepted.append(g)
    return accepted, rejected


def _insert(st, g, built, positions) -> None:
    chain = st[0][g.chain]
    pos_in_chain = next(i for i, r in enumerate(chain)
                        if (r.seqid.num, r.seqid.icode) == (g.before.key[1], g.before.key[2]))
    used = {(r.seqid.num, r.seqid.icode) for r in chain}
    for k, r in enumerate(built):
        res = gemmi.Residue()
        res.name, res.het_flag = r.name, "A"
        num = g.before.key[1] + 1 + k
        icode = " "
        if (num, icode) in used:
            icode = next(c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ" if (num, c) not in used)
        res.seqid = gemmi.SeqId(num, icode)
        used.add((num, icode))
        for atom in r.atoms():
            res.add_atom(_atom(atom.name, atom.element.symbol, positions[atom.index] / 10.0))
        chain.add_residue(res, pos_in_chain + 1 + k)


class OpenMMBackend:
    name = "open-source (PDBFixer + OpenMM)"

    def __init__(self):
        from importlib.metadata import version

        import openmm
        self.version = f"PDBFixer {version('pdbfixer')}, OpenMM {openmm.__version__}"
        self.messages: list[str] = []

    def complete_heavy_atoms(self, st: gemmi.Structure, real_c: set) -> gemmi.Structure:
        prot = subset(st, lambda c, r: is_protein_residue(r))
        fixer = _pdbfixer(prot.make_pdb_string(gemmi.PdbWriteOptions(minimal=True)))
        fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer.missingTerminals = {r: names for r, names in fixer.missingTerminals.items()
                                  if (r.chain.id, int(r.id), r.insertionCode or " ") in real_c}
        fixer.addMissingAtoms(seed=0)
        positions = np.array(fixer.positions.value_in_unit(fixer.positions.unit))
        fixed = [r for r in fixer.topology.residues()]
        ours = [(ch, r) for ch in st[0] for r in ch if is_protein_residue(r)]
        if len(fixed) != len(ours):
            raise RuntimeError("PDBFixer changed the number of residues")
        for (chain, res), fres in zip(ours, fixed):
            present = {a.name for a in res}
            for atom in fres.atoms():
                if atom.name not in present:
                    res.add_atom(_atom(atom.name, atom.element.symbol, positions[atom.index]))
        return st

    def add_caps(self, st: gemmi.Structure, ends) -> gemmi.Structure:
        _add_caps(st, ends.cap_n, ends.cap_c)
        return st

    def add_hydrogens(self, st: gemmi.Structure, states: dict, ligchem: dict, ph: float) -> gemmi.Structure:
        from openmm.app import Modeller, PDBFile

        from .finalize import order_and_segment, residue_from_rdkit

        core_names = WATER | CAPS
        core = subset(st, lambda c, r: is_protein_residue(r) or r.name in core_names)
        core = order_and_segment(core, None)
        pdb = PDBFile(io.StringIO(core.make_pdb_string(gemmi.PdbWriteOptions(minimal=True))))
        variants = []
        for res in pdb.topology.residues():
            key = (res.chain.id, int(res.id), res.insertionCode or " ")
            s = states.get(key)
            if s is None:
                variants.append(None)
            elif s.state == "HIS":
                variants.append(None)  # neutral: Modeller picks HID/HIE by hydrogen bonding
            elif s.state in ("ASH", "GLH", "HIP", "HID", "HIE", "LYN", "CYM", "CYX"):
                variants.append(s.state)
            else:
                variants.append(_DEFAULT_VARIANT.get(s.state))
        modeller = Modeller(pdb.topology, pdb.positions)
        # Every titratable residue has an explicit variant except neutral histidines;
        # Modeller only chooses a neutral tautomer for pH > 6.5, so do not go below 7.
        modeller.addHydrogens(pH=max(ph, 7.0), variants=variants)
        buf = io.StringIO()
        PDBFile.writeFile(modeller.topology, modeller.positions, buf, keepIds=True)
        out = gemmi.read_pdb_string(buf.getvalue(), split_chain_on_ter=True)
        out.setup_entities()
        # Add back everything Modeller did not handle.
        chem_keys = {k for k, lc in ligchem.items() if lc.ok}
        for chain in st[0]:
            for res in chain:
                if is_protein_residue(res) or res.name in core_names:
                    continue
                key = (chain.name, res.seqid.num, res.seqid.icode.strip(), res.name)
                new = residue_from_rdkit(ligchem[key]) if key in chem_keys else res
                target = next((c for c in out[0] if c.name == chain.name), None)
                if target is None:
                    out[0].add_chain(gemmi.Chain(chain.name))
                    target = out[0][len(out[0]) - 1]
                target.add_residue(new)
        return out
