"""Turn backend output into the final, consistently named and ordered structure.

States are read from where the hydrogens actually are (not from what was
requested), so the change log reports what the output contains.
"""

from __future__ import annotations

import gemmi
import numpy as np

from .chem import AMBER_VARIANTS, CAPS, WATER
from .structure import is_protein_residue

H_BOND_MAX = 1.25  # Å, N/O/C to attached hydrogen
H_BOND_MAX_SULFUR = 1.6  # Å: an S-H bond is about 1.3 Å


def _attached_h(res: gemmi.Residue, heavy: gemmi.Atom) -> list[gemmi.Atom]:
    limit = H_BOND_MAX_SULFUR if heavy.element.name == "S" else H_BOND_MAX
    return [a for a in res if a.is_hydrogen() and a.pos.dist(heavy.pos) < limit]


def detect_states(st: gemmi.Structure) -> dict:
    """{(chain, num, icode): state} from hydrogen positions (and SG-SG distance)."""
    sgs = [(ch.name, r.seqid.num, r.seqid.icode, r.find_atom("SG", "*")) for ch in st[0] for r in ch
           if AMBER_VARIANTS.get(r.name, r.name) == "CYS"]
    out = {}
    for ch in st[0]:
        for r in ch:
            parent = AMBER_VARIANTS.get(r.name, r.name)
            key = (ch.name, r.seqid.num, r.seqid.icode)

            def nh(name):
                a = r.find_atom(name, "*")
                return None if a is None else len(_attached_h(r, a))

            if parent == "HIS":
                d1, e2 = nh("ND1"), nh("NE2")
                if d1 is None or e2 is None:
                    continue
                out[key] = "HIP" if d1 and e2 else "HID" if d1 else "HIE" if e2 else "HIS-"
            elif parent == "ASP":
                out[key] = "ASH" if (nh("OD1") or nh("OD2")) else "ASP"
            elif parent == "GLU":
                out[key] = "GLH" if (nh("OE1") or nh("OE2")) else "GLU"
            elif parent == "LYS":
                n = nh("NZ")
                if n is not None:
                    out[key] = "LYN" if n == 2 else "LYS"
            elif parent == "CYS":
                sg = r.find_atom("SG", "*")
                if sg is None:
                    continue
                bonded = any(o[3] is not None and (o[0], o[1], o[2]) != key and o[3].pos.dist(sg.pos) < 2.5
                             for o in sgs)
                out[key] = "CYX" if bonded else ("CYS" if _attached_h(r, sg) else "CYM")
    return out


def _swap(res, a, b):
    x, y = res.find_atom(a, "*"), res.find_atom(b, "*")
    if x is not None and y is not None:
        x.name, y.name = b, a


def normalise(st: gemmi.Structure, states: dict, amber_names: bool) -> None:
    """Residue names for ff14SB variants and AMBER/tleap atom names."""
    for ch in st[0]:
        for r in ch:
            key = (ch.name, r.seqid.num, r.seqid.icode)
            state = states.get(key)
            if state == "ASH":
                if r.find_atom("OD1", "*") and _attached_h(r, r.find_atom("OD1", "*")):
                    _swap(r, "OD1", "OD2")
                for h in _attached_h(r, r.find_atom("OD2", "*")):
                    h.name = "HD2"
            elif state == "GLH":
                if r.find_atom("OE1", "*") and _attached_h(r, r.find_atom("OE1", "*")):
                    _swap(r, "OE1", "OE2")
                for h in _attached_h(r, r.find_atom("OE2", "*")):
                    h.name = "HE2"
            elif state == "LYN":
                for h, name in zip(_attached_h(r, r.find_atom("NZ", "*")), ("HZ2", "HZ3")):
                    h.name = name
            elif state in ("HID", "HIE", "HIP"):
                for h in _attached_h(r, r.find_atom("ND1", "*")):
                    h.name = "HD1"
                for h in _attached_h(r, r.find_atom("NE2", "*")):
                    h.name = "HE2"
            if r.name in ("NMA", "NME"):
                r.name = "NME"
                carbon = r.find_atom("CH3", "*") or r.find_atom("C", "*")
                if carbon is not None:
                    carbon.name = "CH3"
                    for i, h in enumerate(_attached_h(r, carbon), 1):
                        h.name = f"HH3{i}"
            elif r.name == "ACE":
                carbon = r.find_atom("CH3", "*")
                if carbon is not None:
                    for i, h in enumerate(_attached_h(r, carbon), 1):
                        h.name = f"HH3{i}"
            if amber_names and state in AMBER_VARIANTS:
                r.name = state
            elif not amber_names and r.name in AMBER_VARIANTS:
                r.name = AMBER_VARIANTS[r.name]
            if is_protein_residue(r) or r.name in CAPS:
                r.het_flag = "H" if r.name in CAPS else "A"


def snapshot_flippable(st: gemmi.Structure) -> dict:
    snap = {}
    for ch in st[0]:
        for r in ch:
            parent = AMBER_VARIANTS.get(r.name, r.name)
            if parent in ("ASN", "GLN", "HIS"):
                snap[(ch.name, r.seqid.num, r.seqid.icode)] = {
                    a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in r if not a.is_hydrogen()}
    return snap


_FLIP_PAIRS = {"ASN": (("OD1", "ND2"),), "GLN": (("OE1", "NE2"),), "HIS": (("ND1", "CD2"), ("CE1", "NE2"))}


def detect_flips(before: dict, st: gemmi.Structure) -> list[tuple]:
    flips = []
    for ch in st[0]:
        for r in ch:
            key = (ch.name, r.seqid.num, r.seqid.icode)
            old = before.get(key)
            parent = AMBER_VARIANTS.get(r.name, r.name)
            if old is None or parent not in _FLIP_PAIRS:
                continue
            swapped = True
            for a, b in _FLIP_PAIRS[parent]:
                xa, xb = r.find_atom(a, "*"), r.find_atom(b, "*")
                if xa is None or xb is None or a not in old or b not in old:
                    swapped = False
                    break
                pa = np.array([xa.pos.x, xa.pos.y, xa.pos.z])
                pb = np.array([xb.pos.x, xb.pos.y, xb.pos.z])
                if not (np.linalg.norm(pa - old[b]) < 0.6 and np.linalg.norm(pb - old[a]) < 0.6):
                    swapped = False
                    break
            if swapped:
                flips.append((ch.name, r.seqid.num, r.seqid.icode, parent))
    return flips


def residue_from_rdkit(lc) -> gemmi.Residue:
    chain, num, icode, resname = lc.key
    res = gemmi.Residue()
    res.name, res.het_flag = resname, "H"
    res.seqid = gemmi.SeqId(num, icode or " ")
    conf = lc.mol.GetConformer()
    for atom in lc.mol.GetAtoms():
        a = gemmi.Atom()
        a.name = atom.GetPDBResidueInfo().GetName().strip()
        a.element = gemmi.Element(atom.GetSymbol())
        p = conf.GetAtomPosition(atom.GetIdx())
        a.pos = gemmi.Position(p.x, p.y, p.z)
        a.occ, a.b_iso = 1.0, 20.0
        res.add_atom(a)
    return res


def _bonded(a: gemmi.Residue, b: gemmi.Residue) -> bool:
    c, n = a.find_atom("C", "*"), b.find_atom("N", "*")
    return c is not None and n is not None and c.pos.dist(n.pos) < 2.0


def order_and_segment(st: gemmi.Structure, order: dict | None) -> gemmi.Structure:
    """Chains split into continuous segments (so writers emit TER at every break),
    caps next to their partner residues, then ligands, ions and waters."""
    out = gemmi.Structure()
    out.name, out.cell, out.spacegroup_hm = st.name, st.cell, st.spacegroup_hm
    model = gemmi.Model("1")
    names = []
    for ch in st[0]:
        if ch.name not in names:
            names.append(ch.name)
    for name in names:
        residues = [r for ch in st[0] if ch.name == name for r in ch]
        prot = [r for r in residues if is_protein_residue(r) and r.name not in CAPS]
        caps = [r for r in residues if r.name in CAPS]
        rest = [r for r in residues if not is_protein_residue(r) and r.name not in CAPS]
        if order:
            prot.sort(key=lambda r: order.get((name, r.seqid.num, r.seqid.icode), (1e9, r.seqid.num)))
        ordered = list(prot)
        for cap in caps:
            if cap.name == "ACE":
                partner = next((i for i, r in enumerate(ordered) if r.name not in CAPS and _bonded(cap, r)), None)
                if partner is not None:
                    ordered.insert(partner, cap)
                    continue
            else:
                n_cap = cap.find_atom("N", "*")
                partner = next((i for i, r in enumerate(ordered) if r.name not in CAPS and n_cap is not None
                                and r.find_atom("C", "*") is not None
                                and r.find_atom("C", "*").pos.dist(n_cap.pos) < 2.0), None)
                if partner is not None:
                    ordered.insert(partner + 1, cap)
                    continue
            ordered.append(cap)  # unattached cap: keep it rather than lose atoms
        segment = gemmi.Chain(name)
        prev = None
        for r in ordered:
            if prev is not None and (r.name == "ACE" or prev.name == "NME" or not _bonded(prev, r)):
                model.add_chain(segment)
                segment = gemmi.Chain(name)
            segment.add_residue(r)
            prev = r
        if len(segment):
            model.add_chain(segment)
        hets = [r for r in rest if r.name not in WATER] + [r for r in rest if r.name in WATER]
        if hets:
            het_chain = gemmi.Chain(name)
            for r in hets:
                het_chain.add_residue(r)
            model.add_chain(het_chain)
    out.add_model(model)
    return out


def pdb_text(st: gemmi.Structure, ligchem: dict) -> str:
    """PDB with serial numbers, TER records and CONECT records for ligands with chemistry."""
    from .structure import pdb_aliases, rename_residues
    aliases = pdb_aliases(st)
    st = st.clone()
    rename_residues(st, aliases)
    st.setup_entities()
    serials = {}
    serial = 0
    for ch in st[0]:
        for r in ch:
            for a in r:
                serial += 1
                a.serial = serial
                serials[(ch.name, r.seqid.num, r.seqid.icode.strip(), r.name, a.name)] = serial
    opts = gemmi.PdbWriteOptions(preserve_serial=True)
    opts.numbered_ter = False
    opts.conect_records = False
    opts.link_records = False
    text = st.make_pdb_string(opts)
    conect = []
    for lc in ligchem.values():
        if not lc.ok:
            continue
        chain, num, icode, resname = lc.key
        resname = aliases.get(resname, resname)
        names = [a.GetPDBResidueInfo().GetName().strip() for a in lc.mol.GetAtoms()]
        for bond in lc.mol.GetBonds():
            a = serials.get((chain, num, icode, resname, names[bond.GetBeginAtomIdx()]))
            b = serials.get((chain, num, icode, resname, names[bond.GetEndAtomIdx()]))
            if a and b:
                conect.append(f"CONECT{a:5d}{b:5d}")
                conect.append(f"CONECT{b:5d}{a:5d}")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("END")]
    return "\n".join(lines + conect + ["END"]) + "\n"
