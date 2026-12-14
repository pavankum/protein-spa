"""Ligand and cofactor chemistry (checklist Part IV).

PDB coordinates carry no bond orders or hydrogens, "a frequent source of
failure" ([1] §5.1.2). Bond orders are assigned from a trusted definition
(the RCSB Chemical Component Dictionary SMILES, or --ligand-smiles), the 3D
stereochemistry is checked against that definition, and hydrogens are added.
The protonation state is a proposal that always needs review (IV.3, IV.8).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import gemmi

from .sources import fetch_ccd_smiles

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, rdDetermineBonds

    RDLogger.DisableLog("rdApp.*")
except ImportError:  # pragma: no cover - rdkit is a hard dependency in environment.yml
    Chem = None


@dataclass
class LigandChem:
    key: tuple
    label: str
    resname: str
    mol: object | None = None  # RDKit Mol with explicit H, 3D conformer and PDB atom names
    smiles_ref: str | None = None
    source: str = ""
    problems: list[str] = field(default_factory=list)
    stereo_ok: bool | None = None
    charge: int = 0
    charge_before: int = 0
    protomer_note: str = ""
    is_ligand: bool = False
    dist: float | None = None
    messages: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.mol is not None


def _residue_to_mol(res: gemmi.Residue):
    rw = Chem.RWMol()
    conf = Chem.Conformer()
    names = []
    for atom in res:
        if atom.is_hydrogen():
            continue
        a = Chem.Atom(atom.element.atomic_number)
        idx = rw.AddAtom(a)
        conf.SetAtomPosition(idx, (atom.pos.x, atom.pos.y, atom.pos.z))
        names.append(atom.name)
    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    return mol, names


def _set_pdb_info(mol, names: list[str], res: gemmi.Residue, chain: str) -> None:
    counter = 0
    used = set(names)
    for atom in mol.GetAtoms():
        idx = atom.GetIdx()
        if idx < len(names):
            name = names[idx]
        else:
            counter += 1
            name = f"H{counter}"
            while name in used:
                counter += 1
                name = f"H{counter}"
        used.add(name)
        info = Chem.AtomPDBResidueInfo()
        info.SetName(f"{name:<4}" if len(name) == 4 else f" {name:<3}")
        info.SetResidueName(res.name)
        info.SetResidueNumber(res.seqid.num)
        info.SetInsertionCode(res.seqid.icode)
        info.SetChainId(chain)
        info.SetIsHeteroAtom(True)
        atom.SetMonomerInfo(info)


def atom_name(atom) -> str:
    info = atom.GetPDBResidueInfo()
    return info.GetName().strip() if info else ""


def _reasonable_protomer(mol, method: str = "openeye"):
    """OpenEye protomer at pH ~7.4: the reasonable protomer ('openeye') or the neutral-pH model ('fixpka')."""
    try:
        from openeye import oechem, oequacpac
    except ImportError:
        return None, "OpenEye toolkits not installed"
    if not oequacpac.OEQuacPacIsLicensed():
        return None, "OpenEye QUACPAC not licensed"
    oemol = oechem.OEGraphMol()
    ims = oechem.oemolistream()
    ims.SetFormat(oechem.OEFormat_MDL)
    ims.openstring(Chem.MolToMolBlock(Chem.RemoveHs(mol)))
    if not oechem.OEReadMolecule(ims, oemol):
        return None, "OpenEye could not read the ligand"
    from .build_spruce import _Capture
    with _Capture() as cap:
        if method == "fixpka":
            ok = oequacpac.OESetNeutralpHModel(oemol)
        else:
            ok = oequacpac.OEGetReasonableProtomer(oemol)
    _reasonable_protomer.messages = cap.lines
    if not ok:
        return None, f"{'OESetNeutralpHModel' if method == 'fixpka' else 'OEGetReasonableProtomer'} failed"
    oechem.OESuppressHydrogens(oemol)
    oms = oechem.oemolostream()
    oms.SetFormat(oechem.OEFormat_MDL)
    oms.openstring()
    oechem.OEWriteMolecule(oms, oemol)
    new = Chem.MolFromMolBlock(oms.GetString().decode(), removeHs=True)
    if new is None or new.GetNumAtoms() != Chem.RemoveHs(mol).GetNumAtoms():
        return None, "protomer changed the heavy atoms"
    for a, b in zip(Chem.RemoveHs(mol).GetAtoms(), new.GetAtoms()):
        if a.GetAtomicNum() != b.GetAtomicNum():
            return None, "protomer reordered atoms"
    return new, ("OpenEye neutral-pH model (fixpka)" if method == "fixpka" else "OpenEye reasonable protomer")


def _compare_stereo(template, mol, match, names) -> tuple[bool, list[str]]:
    """Compare CIP labels of stereocentres and double bonds between definition and 3D model."""
    from rdkit.Chem import rdCIPLabeler
    t = Chem.Mol(template)
    m = Chem.Mol(mol)
    rdCIPLabeler.AssignCIPLabels(t)
    rdCIPLabeler.AssignCIPLabels(m)
    bad = []
    for t_idx, m_idx in enumerate(match):
        ta = t.GetAtomWithIdx(t_idx)
        if not ta.HasProp("_CIPCode"):
            continue
        ma = m.GetAtomWithIdx(m_idx)
        got = ma.GetProp("_CIPCode") if ma.HasProp("_CIPCode") else "?"
        if got != ta.GetProp("_CIPCode"):
            bad.append(f"{names[m_idx]} ({got} vs {ta.GetProp('_CIPCode')})")
    for bond in t.GetBonds():
        if not bond.HasProp("_CIPCode"):
            continue
        a, b = match[bond.GetBeginAtomIdx()], match[bond.GetEndAtomIdx()]
        mb = m.GetBondBetweenAtoms(a, b)
        got = mb.GetProp("_CIPCode") if mb is not None and mb.HasProp("_CIPCode") else "?"
        if got != bond.GetProp("_CIPCode"):
            bad.append(f"{names[a]}={names[b]} ({got} vs {bond.GetProp('_CIPCode')})")
    return not bad, bad


def build(res: gemmi.Residue, chain: str, smiles: str | None, source: str, protomer: str) -> LigandChem:
    key = (chain, res.seqid.num, res.seqid.icode.strip(), res.name)
    label = f"{res.name} {res.seqid.num}{res.seqid.icode.strip()} ({chain})"
    lc = LigandChem(key, label, res.name, smiles_ref=smiles, source=source)
    if Chem is None:
        lc.problems.append("RDKit not available")
        return lc
    if not smiles:
        lc.problems.append("no reference chemistry (CCD unavailable; pass --ligand-smiles)")
        return lc
    template = Chem.MolFromSmiles(smiles)
    if template is None:
        lc.problems.append("reference SMILES could not be parsed")
        return lc
    template = Chem.RemoveHs(template)
    mol, names = _residue_to_mol(res)
    if mol.GetNumAtoms() != template.GetNumAtoms():
        lc.problems.append(f"structure has {mol.GetNumAtoms()} heavy atoms, the definition has "
                           f"{template.GetNumAtoms()} (incomplete ligand or leaving atoms)")
        return lc
    try:
        rdDetermineBonds.DetermineConnectivity(mol)
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        match = mol.GetSubstructMatch(template)
        if len(match) != template.GetNumAtoms():
            raise ValueError("connectivity does not match the definition")
        # Hydrogen counts and charges come from the definition, atom by atom.
        for t_idx, m_idx in enumerate(match):
            t_atom, m_atom = template.GetAtomWithIdx(t_idx), mol.GetAtomWithIdx(m_idx)
            m_atom.SetFormalCharge(t_atom.GetFormalCharge())
            m_atom.SetNumRadicalElectrons(0)
            m_atom.SetNumExplicitHs(t_atom.GetTotalNumHs())
            m_atom.SetNoImplicit(True)
        Chem.SanitizeMol(mol)
    except (ValueError, RuntimeError, Chem.rdchem.MolSanitizeException) as exc:
        lc.problems.append(f"bond orders could not be matched to the definition ({str(exc).splitlines()[0][:80]})")
        return lc
    # Stereochemistry: compare the 3D-derived CIP labels with the definition, centre by centre.
    Chem.AssignStereochemistryFrom3D(mol)
    lc.stereo_ok, mismatched = _compare_stereo(template, mol, match, names)
    if not lc.stereo_ok:
        lc.problems.append("3D stereochemistry differs from the definition at " + ", ".join(mismatched))
    charge_before = Chem.GetFormalCharge(mol)
    if protomer in ("openeye", "fixpka"):
        _reasonable_protomer.messages = []
        new, note = _reasonable_protomer(mol, protomer)
        lc.messages = list(getattr(_reasonable_protomer, "messages", []))
        if new is not None:
            conf = mol.GetConformer()
            new.RemoveAllConformers()
            new.AddConformer(Chem.Conformer(conf), assignId=True)
            changes = [f"{names[a.GetIdx()]} {a.GetFormalCharge():+d}" for a, b in zip(new.GetAtoms(), mol.GetAtoms())
                       if a.GetFormalCharge() != b.GetFormalCharge()]
            mol = new
            lc.protomer_note = (f"{note}: " + ", ".join(changes)) if changes else f"{note}: no change"
        else:
            lc.protomer_note = f"definition form kept ({note})"
    else:
        lc.protomer_note = "definition form kept (no protomer assignment requested)"
    mol = Chem.AddHs(mol, addCoords=True)
    _set_pdb_info(mol, names, res, chain)
    lc.mol = mol
    lc.charge = Chem.GetFormalCharge(mol)
    lc.charge_before = charge_before
    return lc


def assign_all(st: gemmi.Structure, comps, workdir: Path, offline: bool, ligand_smiles: str | None,
               protomer: str, log, checklist) -> dict:
    """Assign chemistry to every kept non-polymer component that is not water or an ion."""
    wanted = {c.key: c for c in comps if c.decision == "keep"
              and c.kind not in ("water", "metal", "ion")}
    results: dict = {}
    smiles_cache: dict = {}
    for chain in st[0]:
        for res in chain:
            key = (chain.name, res.seqid.num, res.seqid.icode.strip(), res.name)
            comp = wanted.get(key)
            if comp is None:
                continue
            if comp.is_ligand and ligand_smiles:
                smiles, source = ligand_smiles, "--ligand-smiles"
            else:
                if res.name not in smiles_cache:
                    smiles_cache[res.name] = fetch_ccd_smiles(res.name, workdir, offline)
                smiles, source = smiles_cache[res.name], "RCSB Chemical Component Dictionary"
            mode = protomer if comp.kind in ("ligand", "other_ligand") else "none"
            lc = build(res, chain.name, smiles, source, mode)
            lc.is_ligand = comp.is_ligand
            lc.dist = comp.dist
            results[key] = lc
            _log_ligand(lc, comp, log)
    _checklist(results, checklist)
    return results


def _log_ligand(lc: LigandChem, comp, log) -> None:
    items_id = ("IV.1", "IV.2") if comp.is_ligand else ("IV.1", "V.3")
    for msg in lc.messages:
        log.tool(f"OpenEye QUACPAC ({lc.label}): {msg}")
    if lc.ok:
        n_h = sum(1 for a in lc.mol.GetAtoms() if a.GetAtomicNum() == 1)
        log.added(f"{lc.label}: bond orders assigned from the {lc.source}; {n_h} hydrogens added; "
                  f"net charge {lc.charge:+d}", items_id, distance=comp.dist)
        if "no change" not in lc.protomer_note and comp.kind in ("ligand", "other_ligand") \
                and lc.protomer_note.startswith("OpenEye"):
            log.changed(f"{lc.label} protonation set to the {lc.protomer_note}", ("IV.3",), distance=comp.dist)
        if comp.is_ligand:
            log.review(f"{lc.label} protonation and tautomer state ({lc.protomer_note}; charge {lc.charge:+d}) "
                       "must be checked against the assay pH and by a second person", ("IV.3", "IV.8"),
                       distance=0.0)
        if lc.stereo_ok is False:
            log.review(f"{lc.label}: the modelled 3D stereochemistry does not match the {lc.source}; confirm "
                       "which stereoisomer was crystallised and assayed", ("IV.2",), distance=comp.dist)
    else:
        log.review(f"{lc.label}: no chemistry assigned ({'; '.join(lc.problems)}); it is kept as heavy atoms "
                   "only and needs bond orders and hydrogens before parameterisation", ("IV.1",),
                   distance=comp.dist)


def _checklist(results: dict, checklist) -> None:
    ligs = [lc for lc in results.values() if getattr(lc, "is_ligand", False)]
    if not ligs:
        for item in ("IV.1", "IV.2", "IV.3"):
            checklist.set(item, "N/A", "No ligand of interest.")
        return
    bad = [lc for lc in ligs if not lc.ok]
    if bad:
        checklist.set("IV.1", "ACTION", "No chemistry for " + ", ".join(f"{lc.label} ({'; '.join(lc.problems)})"
                                                                         for lc in bad) + ".")
    else:
        checklist.set("IV.1", "PASS", "Bond orders and connectivity of " + ", ".join(lc.label for lc in ligs) +
                      f" matched to the {ligs[0].source}.")
    if any(lc.stereo_ok is False for lc in ligs):
        checklist.set("IV.2", "ACTION", "Modelled stereochemistry differs from the reference definition.")
    elif all(lc.stereo_ok for lc in ligs):
        checklist.set("IV.2", "PASS", "3D stereochemistry matches the reference definition (double-bond "
                      "geometry and atropisomers not checked†).")
    else:
        checklist.set("IV.2", "UNKNOWN", "Stereochemistry not checked: chemistry could not be assigned.")
    notes = "; ".join(f"{lc.label}: {lc.protomer_note}, charge {lc.charge:+d}" for lc in ligs if lc.ok)
    checklist.set("IV.3", "REVIEW", f"Proposed state only ({notes or 'none assigned'}). Bound and unbound "
                  "states at the assay pH were not enumerated.")
    checklist.set("IV.8", "REVIEW", "Charge and tautomer states must be checked by a second experienced person.")


def write_sdf(lc: LigandChem, path: Path) -> None:
    writer = Chem.SDWriter(str(path))
    mol = Chem.Mol(lc.mol)
    mol.SetProp("_Name", lc.label)
    mol.SetProp("reference_smiles", lc.smiles_ref or "")
    mol.SetProp("reference_source", lc.source)
    mol.SetProp("protonation", lc.protomer_note)
    writer.write(mol)
    writer.close()
