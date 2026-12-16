"""OpenEye Spruce backend: side chains, caps and hydrogen placement.

The licence is never read here: the toolkit finds it through the OE_LICENSE
environment variable, which defaults to ~/.oe_license.txt.
"""

from __future__ import annotations

import os
from pathlib import Path

import gemmi

from .structure import pdb_aliases, rename_residues

DEFAULT_LICENSE = Path("~/.oe_license.txt").expanduser()


def ensure_license_env() -> None:
    os.environ.setdefault("OE_LICENSE", str(DEFAULT_LICENSE))


def available() -> tuple[bool, str]:
    ensure_license_env()
    try:
        from openeye import oechem, oespruce
    except ImportError:
        return False, "OpenEye toolkits are not installed"
    if not oechem.OEChemIsLicensed():
        return False, "no valid OpenEye licence found via OE_LICENSE"
    if not oespruce.OESpruceIsLicensed():
        return False, "the OpenEye licence does not cover Spruce"
    return True, f"OpenEye Spruce {oespruce.OESpruceGetRelease()}"


class _Capture:
    """Collect OEThrow warnings during a call so they reach the change log."""

    def __enter__(self):
        from openeye import oechem
        self.oechem = oechem
        self.oss = oechem.oeosstream()
        oechem.OEThrow.SetOutputStream(self.oss)
        return self

    def __exit__(self, *exc):
        self.oechem.OEThrow.SetOutputStream(self.oechem.oeerr)
        text = self.oss.str()
        self.lines = [ln.strip() for ln in (text.decode() if isinstance(text, bytes) else text).splitlines()
                      if ln.strip()]
        return False


def to_oe(st: gemmi.Structure, aliases: dict | None = None):
    from openeye import oechem
    if aliases:
        st = st.clone()
        rename_residues(st, aliases)
    mol = oechem.OEGraphMol()
    ims = oechem.oemolistream()
    ims.SetFormat(oechem.OEFormat_PDB)
    ims.SetFlavor(oechem.OEFormat_PDB, oechem.OEIFlavor_PDB_Default | oechem.OEIFlavor_PDB_DATA)
    ims.openstring(st.make_pdb_string(gemmi.PdbWriteOptions(minimal=True)))
    if not oechem.OEReadMolecule(ims, mol):
        raise RuntimeError("OpenEye could not read the structure")
    return mol


def from_oe(mol, aliases: dict | None = None) -> gemmi.Structure:
    from openeye import oechem
    oms = oechem.oemolostream()
    oms.SetFormat(oechem.OEFormat_PDB)
    oms.SetFlavor(oechem.OEFormat_PDB, oechem.OEOFlavor_PDB_OrderAtoms | oechem.OEOFlavor_PDB_CurrentResidues)
    oms.openstring()
    oechem.OEWriteMolecule(oms, mol)
    text = oms.GetString().decode()
    lines = [ln for ln in text.splitlines() if ln.startswith(("ATOM", "HETATM", "TER", "END", "MODEL", "ENDMDL"))]
    st = gemmi.read_pdb_string("\n".join(lines) + "\n", split_chain_on_ter=True)
    rename_residues(st, {v: k for k, v in (aliases or {}).items()})
    return st


class _ResiduePred:
    """Factory for an OE atom predicate matching residues by (chain, number, icode)."""

    @staticmethod
    def make(keys: set):
        from openeye import oechem

        class Pred(oechem.OEUnaryAtomPred):
            def __init__(self, k):
                oechem.OEUnaryAtomPred.__init__(self)
                self.k = k

            def __call__(self, atom):
                r = oechem.OEAtomGetResidue(atom)
                icode = r.GetInsertCode() or " "
                return (r.GetChainID(), r.GetResidueNumber(), icode if icode.strip() else " ") in self.k

            def CreateCopy(self):
                return Pred(self.k).__disown__()

        return Pred(keys)


def _norm_keys(keys) -> set:
    return {(c, n, i if i.strip() else " ") for c, n, i in keys}


class SpruceBackend:
    name = "OpenEye Spruce"

    def __init__(self, flips: bool = True):
        self.flips = flips
        ok, why = available()
        if not ok:
            raise RuntimeError(why)
        from openeye import oechem, oespruce
        self.oechem, self.oespruce = oechem, oespruce
        self.version = f"OpenEye Toolkits {oechem.OEToolkitsGetRelease()}, Spruce {oespruce.OESpruceGetRelease()}"
        self.messages: list[str] = []

    def _keep(self, lines):
        for line in lines:
            if line not in self.messages:
                self.messages.append(line)

    # ---- heavy atoms ------------------------------------------------------
    def complete_heavy_atoms(self, st: gemmi.Structure, real_c: set) -> gemmi.Structure:
        aliases = pdb_aliases(st)
        mol = to_oe(st, aliases)
        opts = self.oespruce.OESidechainBuilderOptions()
        opts.SetDeleteClashingSolvent(True)
        with _Capture() as cap:
            self.oespruce.OEBuildSidechains(mol, opts)
        self._keep(cap.lines)
        return from_oe(mol, aliases)

    def add_caps(self, st: gemmi.Structure, ends) -> gemmi.Structure:
        # Spruce caps every chain end it finds, so exclude everything except the ends that were
        # asked for: protecting only the true termini also capped ends the settings ruled out.
        wanted = _norm_keys(ends.cap_n | ends.cap_c)
        if not wanted:
            return st
        aliases = pdb_aliases(st)
        mol = to_oe(st, aliases)
        everything = {(ch.name, r.seqid.num, r.seqid.icode if r.seqid.icode.strip() else " ")
                      for ch in st[0] for r in ch}
        exclude = _ResiduePred.make(everything - wanted)
        opts = self.oespruce.OECapBuilderOptions()
        with _Capture() as cap:
            self.oespruce.OECapTermini(mol, exclude, opts)
        self._keep(cap.lines)
        return from_oe(mol, aliases)

    # ---- hydrogens --------------------------------------------------------
    def add_hydrogens(self, st: gemmi.Structure, states: dict, ligchem: dict, ph: float) -> gemmi.Structure:
        """Place hydrogens; PROPKA decides charge states, Spruce decides tautomers and flips.

        If the optimiser changes a residue's charge state anyway, that state is
        forced back and hydrogens are placed again. Overrides are recorded in
        ``self.overrides`` so the change log can show the disagreement.
        """
        from dataclasses import replace

        from .finalize import detect_states
        out = self._place(st, states, ligchem)
        got = detect_states(out)
        fixes = {}
        self.overrides = []
        for key, s in states.items():
            g = got.get(key)
            if g is None or _charge(g) == _charge(s.state):
                continue
            if s.state == "HIS":
                taut = _better_tautomer(out, key)
                fixes[key] = replace(s, state=taut, forced=True,
                                     reason=f"{s.reason}; {taut} kept from the better hydrogen bond")
            elif s.state in _PROTONS:
                fixes[key] = replace(s, forced=True)
            else:
                continue
            self.overrides.append((key, g, fixes[key].state))
        self.final_states = {**states, **fixes}
        if fixes:
            out = self._place(st, self.final_states, ligchem)
        return out

    def _place(self, st: gemmi.Structure, states: dict, ligchem: dict) -> gemmi.Structure:
        oechem = self.oechem
        chem_keys = {k for k, lc in ligchem.items() if lc.ok}
        base = st.clone()
        for chain in base[0]:
            for i in reversed(range(len(chain))):
                r = chain[i]
                if (chain.name, r.seqid.num, r.seqid.icode.strip(), r.name) in chem_keys:
                    del chain[i]
        base.remove_empty_chains()
        aliases = pdb_aliases(st)
        mol = to_oe(base, aliases)
        for key in chem_keys:
            self._add_ligand(mol, ligchem[key], aliases.get(key[3], key[3]))
        _ensure_disulfides(mol, states)
        bypass = _apply_states(oechem, mol, states)
        # Never let the optimiser touch ligands (already protonated) or groups
        # without defined chemistry (it would saturate them with hydrogens).
        for atom in mol.GetAtoms():
            r = oechem.OEAtomGetResidue(atom)
            if r.IsHetAtom() and r.GetName().strip() not in ("HOH", "WAT", "ACE", "NME", "NMA"):
                bypass.add(atom.GetIdx())
        pred = _IndexPred.make(bypass)
        opts = oechem.OEPlaceHydrogensOptions()
        opts.SetBypassPredicate(pred)
        if not self.flips:
            opts.SetNoFlipPredicate(oechem.OEIsTrueAtom())
        details = oechem.OEPlaceHydrogensDetails()
        with _Capture() as cap:
            ok = oechem.OEPlaceHydrogens(mol, details, opts)
        self._keep(cap.lines)
        if not ok:
            raise RuntimeError("OEPlaceHydrogens failed: " + "; ".join(cap.lines[-3:]))
        return from_oe(mol, aliases)

    def _add_ligand(self, mol, lc, resname: str) -> None:
        from rdkit import Chem
        oechem = self.oechem
        lig = oechem.OEGraphMol()
        ims = oechem.oemolistream()
        ims.SetFormat(oechem.OEFormat_MDL)
        ims.openstring(Chem.MolToMolBlock(lc.mol))
        oechem.OEReadMolecule(ims, lig)
        chain, num, icode, _ = lc.key
        for oe_atom, rd_atom in zip(lig.GetAtoms(), lc.mol.GetAtoms()):
            info = rd_atom.GetPDBResidueInfo()
            res = oechem.OEResidue()
            res.SetName(resname)
            res.SetChainID(chain)
            res.SetResidueNumber(num)
            res.SetInsertCode(icode or " ")
            res.SetHetAtom(True)
            oechem.OEAtomSetResidue(oe_atom, res)
            oe_atom.SetName(info.GetName().strip())
        oechem.OEAddMols(mol, lig)


class _IndexPred:
    @staticmethod
    def make(indices: set):
        from openeye import oechem

        class Pred(oechem.OEUnaryAtomPred):
            def __init__(self, idx):
                oechem.OEUnaryAtomPred.__init__(self)
                self.idx = idx

            def __call__(self, atom):
                return atom.GetIdx() in self.idx

            def CreateCopy(self):
                return Pred(self.idx).__disown__()

        return Pred(indices)


def _residue_atoms(oechem, mol):
    out: dict = {}
    for atom in mol.GetAtoms():
        r = oechem.OEAtomGetResidue(atom)
        icode = r.GetInsertCode()
        key = (r.GetChainID(), r.GetResidueNumber(), icode if icode.strip() else " ")
        out.setdefault(key, {})[atom.GetName().strip()] = atom
    return out


def _ensure_disulfides(mol, states: dict) -> None:
    from openeye import oechem
    sg = []
    atoms = _residue_atoms(oechem, mol)
    for key, s in states.items():
        if s.state == "CYX":
            a = atoms.get((key[0], key[1], key[2] if key[2].strip() else " "), {}).get("SG")
            if a is not None:
                sg.append(a)
    for i in range(len(sg)):
        for j in range(i + 1, len(sg)):
            if oechem.OEGetDistance(mol, sg[i], sg[j]) < 2.5 and mol.GetBond(sg[i], sg[j]) is None:
                mol.NewBond(sg[i], sg[j], 1)


_RING_BONDS = {
    # imidazole bond orders per histidine state
    "HID": {("CG", "CD2"): 2, ("CE1", "NE2"): 2, ("ND1", "CE1"): 1, ("CG", "ND1"): 1, ("CD2", "NE2"): 1},
    "HIE": {("CG", "CD2"): 2, ("ND1", "CE1"): 2, ("CE1", "NE2"): 1, ("CG", "ND1"): 1, ("CD2", "NE2"): 1},
    "HIP": {("CG", "CD2"): 2, ("ND1", "CE1"): 2, ("CE1", "NE2"): 1, ("CG", "ND1"): 1, ("CD2", "NE2"): 1},
}
_PROTONS = {
    # state -> {atom: (number of H, formal charge)}
    "ASP": {"OD2": (0, -1), "OD1": (0, 0)},
    "GLU": {"OE2": (0, -1), "OE1": (0, 0)},
    "LYS": {"NZ": (3, 1)},
    "CYS": {"SG": (1, 0)},
    "ASH": {"OD2": (1, 0), "OD1": (0, 0)},
    "GLH": {"OE2": (1, 0), "OE1": (0, 0)},
    "LYN": {"NZ": (2, 0)},
    "CYM": {"SG": (0, -1)},
    "HID": {"ND1": (1, 0), "NE2": (0, 0)},
    "HIE": {"ND1": (0, 0), "NE2": (1, 0)},
    "HIP": {"ND1": (1, 1), "NE2": (1, 0)},
}


def _apply_states(oechem, mol, states: dict) -> set:
    """Impose forced protonation states with explicit hydrogens; return atom indices to bypass."""
    atoms = _residue_atoms(oechem, mol)
    bypass: set = set()
    for key, s in states.items():
        if not s.forced or s.state not in _PROTONS:
            continue
        res_atoms = atoms.get((key[0], key[1], key[2] if key[2].strip() else " "))
        if not res_atoms:
            continue
        for (a, b), order in _RING_BONDS.get(s.state, {}).items():
            if a in res_atoms and b in res_atoms:
                bond = mol.GetBond(res_atoms[a], res_atoms[b])
                if bond is not None:
                    bond.SetOrder(order)
                    bond.SetAromatic(False)
        for name, (n_h, charge) in _PROTONS[s.state].items():
            atom = res_atoms.get(name)
            if atom is None:
                continue
            for nbr in list(atom.GetAtoms()):
                if nbr.GetAtomicNum() == 1:
                    mol.DeleteAtom(nbr)
            atom.SetFormalCharge(charge)
            atom.SetImplicitHCount(n_h)
            oechem.OEAddExplicitHydrogens(mol, atom)
            oechem.OESet3DHydrogenGeom(mol, atom)
            bypass.add(atom.GetIdx())
        if s.state in ("ASH", "GLH", "ASP", "GLU"):
            asp = s.state in ("ASH", "ASP")
            oxygen = res_atoms["OD2" if asp else "OE2"]
            other = res_atoms["OD1" if asp else "OE1"]
            carbon = res_atoms["CG" if asp else "CD"]
            for o, order in ((oxygen, 1), (other, 2)):
                bond = mol.GetBond(carbon, o)
                if bond is not None:
                    bond.SetOrder(order)
    # Bypass the hydrogens just added too.
    for idx in list(bypass):
        atom = mol.GetAtom(oechem.OEHasAtomIdx(idx))
        if atom is not None:
            for nbr in atom.GetAtoms():
                if nbr.GetAtomicNum() == 1:
                    bypass.add(nbr.GetIdx())
    return bypass


def _charge(state: str) -> int:
    return {"HIP": 1, "LYS": 1, "ASP": -1, "GLU": -1, "CYM": -1, "HIS-": -1}.get(state, 0)


def _better_tautomer(st: gemmi.Structure, key: tuple) -> str:
    """HID or HIE: keep the ring N-H whose hydrogen makes the shorter hydrogen bond."""
    chain, num, icode = key
    res = next((r for ch in st[0] if ch.name == chain for r in ch
                if r.seqid.num == num and r.seqid.icode == icode), None)
    if res is None:
        return "HIE"
    acceptors = [a for ch in st[0] for r in ch if r is not res and not (ch.name == chain and r.seqid.num == num)
                 for a in r if a.element.name in ("N", "O")]
    best = {}
    for h_name, taut in (("HD1", "HID"), ("HE2", "HIE")):
        h = res.find_atom(h_name, "*")
        if h is None or not acceptors:
            continue
        d = min(h.pos.dist(a.pos) for a in acceptors)
        best[taut] = d
    if not best:
        return "HIE"
    return min(best, key=best.get) if min(best.values()) < 2.6 else "HIE"
