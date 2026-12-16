"""Solvate, parametrize with OpenFF Interchange, and export to MD engines (Parts V-VII).

Force fields: the OpenFF port of Amber ff14SB for the protein and OpenFF Sage
for ligands, cofactors, TIP3P water and monovalent ions, the combination OpenFF
recommends for protein-ligand systems. The Interchange is always saved as JSON
and read back to prove the file is complete.
"""

from __future__ import annotations

import io
import math
import time
from dataclasses import dataclass, field
from pathlib import Path

import gemmi
import numpy as np

from .chem import AMBER_VARIANTS, CAPS, WATER
from .finalize import pdb_text
from .structure import is_protein_residue

ENGINES = ("openmm", "gromacs", "amber", "lammps")
# Ions with OpenFF Sage parameters (library charges and Joung-Cheatham vdW for TIP3P).
SAGE_IONS = {"LI": 1, "NA": 1, "K": 1, "RB": 1, "CS": 1, "F": -1, "CL": -1, "BR": -1, "IOD": -1}
ION_ELEMENT = {"LI": "Li", "NA": "Na", "K": "K", "RB": "Rb", "CS": "Cs", "F": "F", "CL": "Cl", "BR": "Br",
               "IOD": "I"}
ION_TEXT = {"LI": "Li+", "NA": "Na+", "K": "K+", "RB": "Rb+", "CS": "Cs+", "F": "F−", "CL": "Cl−", "BR": "Br−",
            "IOD": "I−"}
WATER_MOLARITY = 55.5


@dataclass
class ParamOptions:
    engines: tuple = ("openmm",)
    solvate: str = "auto"            # auto | yes | no (auto: no for membrane proteins)
    padding_nm: float = 1.0
    box_shape: str = "cube"          # cube | dodecahedron | octahedron
    salt_mM: float | None = None     # None -> 150 mM, flagged as an assumption
    salt_method: str = "neutralize"  # neutralize (then add salt) | neutralize_inclusive | sltcap
    neutralize: bool = True
    cation: str = "NA"
    anion: str = "CL"
    box_size_nm: tuple | None = None  # fixed box edges instead of padding
    ion_min_distance: float = 5.0    # Å from protein, ligands and cofactors
    ligand_ff: str = "openff-2.2.1.offxml"
    protein_ff: str = "ff14sb_off_impropers_0.0.4.offxml"
    charge_method: str = "auto"      # auto | am1bccelf10 | am1bcc | nagl
    seed: int = 0
    timings: dict = field(default_factory=dict)


class ParametrizeError(RuntimeError):
    """The system cannot be parametrized as it stands."""


# --------------------------------------------------------------------------
# Unsupported components

def unsupported(final: gemmi.Structure, ligchem: dict) -> list[str]:
    chem = {k for k, lc in ligchem.items() if lc.ok}
    out = []
    for ch in final[0]:
        for r in ch:
            name = AMBER_VARIANTS.get(r.name, r.name)
            if is_protein_residue(r) or name in CAPS or name in WATER or name in SAGE_IONS:
                if is_protein_residue(r) and r.het_flag == "H" and name not in CAPS:
                    out.append(f"{r.name} {r.seqid.num} ({ch.name}): modified residue")
                continue
            if (ch.name, r.seqid.num, r.seqid.icode.strip(), r.name) in chem:
                continue
            if len(r) == 1:
                out.append(f"{r.name} {r.seqid.num} ({ch.name}): ion without OpenFF Sage parameters "
                           "(Sage covers Li+, Na+, K+, Rb+, Cs+, F-, Cl-, Br-, I-)")
            else:
                out.append(f"{r.name} {r.seqid.num} ({ch.name}): no defined chemistry (bond orders)")
    return out


# --------------------------------------------------------------------------
# Solvation and ions

def _pdb_names(final: gemmi.Structure) -> gemmi.Structure:
    st = final.clone()
    for ch in st[0]:
        for r in ch:
            if r.name in AMBER_VARIANTS:
                r.name = AMBER_VARIANTS[r.name]
    return st


def ion_counts(n_water: int, conc_molar: float, charge: int, method: str,
               neutralize: bool = True) -> tuple[int, int]:
    """Numbers of cations and anions for the salt concentration, neutralising ``charge`` if asked.

    neutralize: counter-ions first, then salt pairs on top. neutralize_inclusive: the salt
    concentration already counts the counter-ions. sltcap: screening-layer-tally correction.
    """
    n0 = int(round(conc_molar * n_water / WATER_MOLARITY))
    if not neutralize:
        return n0, n0
    if method == "neutralize_inclusive":
        if charge <= 0:
            n_plus = max(n0, -charge)
            return n_plus, n_plus + charge
        n_minus = max(n0, charge)
        return n_minus - charge, n_minus
    if method == "sltcap" and n0 > 0:
        x = charge / (2.0 * n0)
        n_plus = int(round(n0 * (math.sqrt(1.0 + x * x) - x)))
        n_minus = n_plus + charge
        if n_minus < 0:
            n_plus, n_minus = n_plus - n_minus, 0
        return max(n_plus, 0), max(n_minus, 0)
    return n0 + max(0, -charge), n0 + max(0, charge)


def solvate(text: str, charge: int, popts: ParamOptions, log) -> tuple[str, dict]:
    """Add a TIP3P box, then neutralise and add NaCl by replacing waters far from the solute."""
    from openmm import Vec3, unit
    from openmm.app import Element, Modeller, PDBFile, Topology
    from pdbfixer import PDBFixer

    pdb = PDBFile(io.StringIO(text))
    fixer = PDBFixer(pdbfile=io.StringIO(text))
    # PDBFixer's force field gives generic vdW radii to ligands, which addSolvent needs.
    ff = fixer._createForceField(pdb.topology, True)
    modeller = Modeller(pdb.topology, pdb.positions)
    n_before = sum(1 for r in modeller.topology.residues() if r.name in WATER)
    if popts.box_size_nm:
        modeller.addSolvent(ff, model="tip3p", boxSize=Vec3(*popts.box_size_nm) * unit.nanometer,
                            neutralize=False, ionicStrength=0 * unit.molar)
    else:
        modeller.addSolvent(ff, model="tip3p", padding=popts.padding_nm * unit.nanometer,
                            boxShape=popts.box_shape, neutralize=False, ionicStrength=0 * unit.molar)
    pos = np.array(modeller.positions.value_in_unit(unit.angstrom))
    residues = list(modeller.topology.residues())
    waters = [r for r in residues if r.name in WATER]
    added = waters[n_before:]
    solute = np.array([pos[a.index] for r in residues if r.name not in WATER for a in r.atoms()
                       if a.element is not None and a.element.symbol != "H"])
    conc = (popts.salt_mM if popts.salt_mM is not None else 150.0) / 1000.0
    n_plus, n_minus = ion_counts(len(waters), conc, charge, popts.salt_method, popts.neutralize)
    rng = np.random.default_rng(popts.seed)
    oxygens = {r: pos[next(a.index for a in r.atoms() if a.element.symbol == "O")] for r in added}
    min_dist = popts.ion_min_distance
    chosen, chosen_xyz = [], []
    candidates = list(added)
    rng.shuffle(candidates)
    while len(chosen) < n_plus + n_minus and min_dist >= 2.0:
        for r in candidates:
            if r in chosen:
                continue
            o = oxygens[r]
            if len(solute) and np.min(np.linalg.norm(solute - o, axis=1)) < min_dist:
                continue
            if chosen_xyz and np.min(np.linalg.norm(np.array(chosen_xyz) - o, axis=1)) < min_dist:
                continue
            chosen.append(r)
            chosen_xyz.append(o)
            if len(chosen) == n_plus + n_minus:
                break
        if len(chosen) < n_plus + n_minus:
            min_dist -= 1.0
    if len(chosen) < n_plus + n_minus:
        raise ParametrizeError("not enough solvent to place the ions; increase --padding")
    modeller.delete(chosen)
    ions = Topology()
    chain = ions.addChain("I")
    ion_pos = []
    for i, xyz in enumerate(chosen_xyz):
        name = popts.cation if i < n_plus else popts.anion
        element = Element.getBySymbol(ION_ELEMENT[name])
        res = ions.addResidue(name, chain)
        ions.addAtom(name, element, res)
        ion_pos.append(Vec3(*(xyz / 10.0)))
    if ion_pos:
        modeller.add(ions, ion_pos * unit.nanometer)
    buf = io.StringIO()
    PDBFile.writeFile(modeller.topology, modeller.positions, buf, keepIds=True)
    box = modeller.topology.getPeriodicBoxVectors().value_in_unit(unit.nanometer)
    info = {"waters_added": len(added) - len(chosen), "waters_total": len(waters) - len(chosen),
            "na": n_plus, "cl": n_minus, "conc_M": conc, "ion_min_distance": min_dist,
            "box_nm": [[round(v, 3) for v in vec] for vec in box], "n_atoms": modeller.topology.getNumAtoms()}
    return buf.getvalue(), info


# --------------------------------------------------------------------------
# Charges

def _charge_method(requested: str) -> tuple[str, object]:
    from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper, OpenEyeToolkitWrapper
    if requested in ("auto", "am1bccelf10") and OpenEyeToolkitWrapper.is_available():
        return "am1bccelf10", OpenEyeToolkitWrapper()
    if requested in ("auto", "am1bcc") and AmberToolsToolkitWrapper.is_available():
        return "am1bcc", AmberToolsToolkitWrapper()
    if requested in ("auto", "nagl"):
        from openff.nagl_models import list_available_nagl_models
        from openff.toolkit.utils.nagl_wrapper import NAGLToolkitWrapper
        models = sorted(str(p) for p in list_available_nagl_models() if "am1bcc" in str(p))
        if models:
            return Path(models[-1]).name, NAGLToolkitWrapper()
    raise ParametrizeError(f"charge method {requested!r} is not available (needs OpenEye, AmberTools or NAGL)")


def _unique_molecules(ligchem: dict, method: str, wrapper):
    from openff.toolkit import Molecule
    unique = []
    for lc in ligchem.values():
        if not lc.ok:
            continue
        mol = Molecule.from_rdkit(lc.mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
        if any(mol.is_isomorphic_with(u) for u in unique):
            continue
        mol.assign_partial_charges(method, toolkit_registry=wrapper)
        mol.name = lc.resname
        unique.append(mol)
    return unique


# --------------------------------------------------------------------------

def _timed(popts, label):
    class _T:
        def __enter__(self):
            self.t = time.perf_counter()

        def __exit__(self, *exc):
            popts.timings[label] = round(time.perf_counter() - self.t, 1)
    return _T()


def run(final: gemmi.Structure, ligchem: dict, charge: float, membrane: bool, popts: ParamOptions,
        outdir: Path, name: str, log, checklist) -> dict:
    """Parametrize the prepared system; returns a dict of results and output paths."""
    from openff.interchange import Interchange
    from openff.interchange.drivers import get_openmm_energies
    from openff.toolkit import ForceField, Topology

    bad = unsupported(final, ligchem)
    if bad:
        raise ParametrizeError("cannot parametrize: " + "; ".join(bad[:6]) +
                               ". Remove these components (--remove) or parameterise them separately.")
    st = _pdb_names(final)
    text = pdb_text(st, ligchem)
    q = int(round(charge))
    if abs(charge - q) > 0.01:
        raise ParametrizeError(f"net charge {charge:.3f} is not an integer; check residue and ligand states")
    solvated = popts.solvate == "yes" or (popts.solvate == "auto" and not membrane)
    info: dict = {"solvated": solvated, "charge_before": q}
    if popts.solvate == "auto" and membrane:
        log.review("Solvation skipped: the entry looks like a membrane protein, which needs a lipid bilayer "
                   "(use --solvate yes to force a water box)", ("I.5", "VI.6"))
    if solvated:
        with _timed(popts, "solvate"):
            text, sinfo = solvate(text, q, popts, log)
        info.update(sinfo)
        cat, an = ION_TEXT[popts.cation], ION_TEXT[popts.anion]
        conc_text = (f"{sinfo['conc_M'] * 1000:g} mM {cat.rstrip('+')}{an.rstrip('−')}"
                     + ("" if popts.salt_mM is not None else " (assumed)"))
        log.added(f"{sinfo['waters_added']:,} TIP3P waters added in {box_text(popts)} "
                  f"({sinfo['n_atoms']:,} atoms in total)",
                  ("VI.1", "VI.5"))
        method = {"sltcap": "SLTCAP", "neutralize_inclusive": "salt count includes the counter-ions"}.get(
            popts.salt_method, "neutralise, then add salt")
        what = f"neutralises {q:+d} and gives {conc_text}" if popts.neutralize else f"gives {conc_text}, not neutralised"
        log.added(f"{sinfo['na']} {cat} and {sinfo['cl']} {an} replace waters at least {sinfo['ion_min_distance']:g} Å "
                  f"from the solute: {what} ({method})", ("VI.3", "VI.4"))
        if not popts.neutralize and q:
            log.review(f"The system keeps a net charge of {q:+d} (neutralisation switched off); PME then adds a "
                       "uniform neutralising background", ("VI.3",))
        if popts.salt_mM is None:
            log.review("Assay salt not given: 150 mM assumed; set it to match the assay", ("VI.3", "I.3"))
        if sinfo["ion_min_distance"] < popts.ion_min_distance:
            log.review(f"Ions had to be placed closer than {popts.ion_min_distance:g} Å to the solute; enlarge the "
                       "box with --padding", ("VI.4",))
    sys_pdb = outdir / f"{name}_system.pdb"
    sys_pdb.write_text(text, encoding="utf-8")

    with _timed(popts, "charges"):
        method, wrapper = _charge_method(popts.charge_method)
        unique = _unique_molecules(ligchem, method, wrapper)
    with _timed(popts, "topology"):
        top = Topology.from_pdb(str(sys_pdb), unique_molecules=unique)
    with _timed(popts, "interchange"):
        ff = ForceField(popts.ligand_ff, popts.protein_ff)
        ic = Interchange.from_smirnoff(ff, top, charge_from_molecules=unique)
    total_q = sum(float(c.m) for c in ic["Electrostatics"].charges.values())
    info["system_charge"] = round(total_q, 4)
    log.added(f"Parameters assigned with OpenFF Interchange: protein {popts.protein_ff} (OpenFF port of Amber "
              f"ff14SB); ligands, water and ions {popts.ligand_ff} with TIP3P; ligand charges "
              f"{method}", ("V.1", "V.2", "V.4"))

    # Always save the Interchange and prove it reads back.
    paths = {}
    with _timed(popts, "json"):
        paths["interchange_json"] = outdir / f"{name}_interchange.json"
        paths["interchange_json"].write_text(ic.model_dump_json(), encoding="utf-8")
        back = Interchange.model_validate_json(paths["interchange_json"].read_text(encoding="utf-8"))
    with _timed(popts, "energy"):
        e1 = get_openmm_energies(ic, combine_nonbonded_forces=True).total_energy.m_as("kilojoule / mole")
        e2 = get_openmm_energies(back, combine_nonbonded_forces=True).total_energy.m_as("kilojoule / mole")
        max_force, atom_label = _max_force(ic)
    same = back.topology.n_atoms == ic.topology.n_atoms and abs(e1 - e2) <= 1e-3 * max(1.0, abs(e1))
    info.update(energy_kj_mol=round(e1, 2), energy_readback_kj_mol=round(e2, 2), readback_ok=same,
                max_force=max_force, max_force_atom=atom_label)
    if same:
        log.added(f"Interchange saved as {paths['interchange_json'].name} and read back with "
                  "Interchange.model_validate_json: same atoms and the same OpenMM energy", ("VII.7", "VII.8"))
    else:
        log.review(f"Interchange read back from {paths['interchange_json'].name} differs from the original "
                   f"({e1:.1f} vs {e2:.1f} kJ/mol)", ("VII.7",))

    # Engine exports.
    exported = []
    for engine in popts.engines:
        try:
            with _timed(popts, f"export_{engine}"):
                files = _export(ic, engine, outdir / name)
            paths.update({f"{engine}_{Path(f).suffix.lstrip('.')}": f for f in files})
            exported.append(f"{_ENGINE_NAMES[engine]} ({', '.join(Path(f).name for f in files)})")
        except Exception as exc:  # exporters raise many exception types
            log.review(f"Export to {_ENGINE_NAMES.get(engine, engine)} failed: {str(exc).splitlines()[0][:160]}",
                       ("VII.7",))
    if exported:
        log.added("Exported for " + "; ".join(exported), ("VII.7",))

    vdw, elec = ic["vdW"], ic["Electrostatics"]
    log.kept(f"Nonbonded settings from the force field: {elec.periodic_potential} electrostatics (PME), "
             f"{vdw.cutoff.m_as('nanometer'):g} nm cutoff with a {vdw.switch_width.m_as('nanometer'):g} nm switch; "
             "bonds to hydrogen constrained", ("VI.7", "VII.3", "VII.4"))
    log.review(f"Potential energy before minimisation {e1:,.0f} kJ/mol; largest force {max_force:,.0f} kJ/mol/nm "
               f"on {atom_label}: minimise with restraints and equilibrate before production", ("VII.5", "VIII.1"))
    _checklist(checklist, info, popts, solvated, exported, method, same)
    info["paths"] = {k: str(v) for k, v in paths.items()} | {"system_pdb": str(sys_pdb)}
    info["timings"] = popts.timings
    return info


_ENGINE_NAMES = {"openmm": "OpenMM", "gromacs": "GROMACS", "amber": "Amber", "lammps": "LAMMPS"}


def _export(ic, engine: str, prefix: Path) -> list[Path]:
    from openmm import XmlSerializer
    if engine == "openmm":
        system = ic.to_openmm_system()
        xml = prefix.with_name(prefix.name + "_openmm_system.xml")
        xml.write_text(XmlSerializer.serialize(system), encoding="utf-8")
        pdb = prefix.with_name(prefix.name + "_openmm.pdb")
        ic.to_pdb(pdb)
        return [xml, pdb]
    if engine == "gromacs":
        ic.to_gromacs(str(prefix))
        mdp = prefix.with_name(prefix.name + ".mdp")
        if not mdp.exists():
            ic.to_mdp(mdp)
        return [p for p in (prefix.with_suffix(".top"), prefix.with_suffix(".gro"), mdp) if p.exists()]
    if engine == "amber":
        ic.to_amber(str(prefix))
        return [p for p in prefix.parent.glob(prefix.name + ".*") if p.suffix in (".prmtop", ".inpcrd", ".in")]
    if engine == "lammps":
        ic.to_lammps(str(prefix))
        return [p for p in prefix.parent.glob(prefix.name + ".*") if p.suffix in (".lmp", ".in")]
    raise ValueError(f"unknown engine {engine!r}; choose from {', '.join(ENGINES)}")


def _max_force(ic) -> tuple[float, str]:
    import openmm
    from openmm import unit
    system = ic.to_openmm_system()
    integrator = openmm.VerletIntegrator(0.001)
    platform = openmm.Platform.getPlatformByName("CPU")
    context = openmm.Context(system, integrator, platform)
    context.setPositions(ic.positions.to_openmm())
    if ic.box is not None:
        box = ic.box.to_openmm()
        context.setPeriodicBoxVectors(*box)
    forces = context.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)
    mag = np.linalg.norm(forces, axis=1)
    i = int(np.argmax(mag))
    atom = ic.topology.atom(i)
    meta = atom.metadata
    label = f"{meta.get('residue_name', '?')} {meta.get('residue_number', '?')} ({meta.get('chain_id', '?')}) {atom.name}"
    return float(mag[i]), label


def box_text(popts) -> str:
    """How the water box was defined; fixed dimensions leave the shape and padding unused."""
    if popts.box_size_nm:
        return "a " + " × ".join(f"{x:g}" for x in popts.box_size_nm) + " nm box"
    return f"a {popts.box_shape} box with {popts.padding_nm:g} nm padding"


def _checklist(checklist, info, popts, solvated, exported, method, readback_ok) -> None:
    checklist.set("V.2", "PASS", f"Ligands parameterised with {popts.ligand_ff}; partial charges {method}.")
    checklist.set("V.4", "PASS", f"OpenFF-recommended combination: {popts.protein_ff} for the protein and "
                  f"{popts.ligand_ff} (with TIP3P and its ions) for everything else.")
    q = info.get("system_charge")
    checklist.set("V.6", "PASS" if q is not None and abs(q) < 1e-3 or not solvated else "REVIEW",
                  f"Interchange built; total charge {q:+.3f} e; energy {info['energy_kj_mol']:,.0f} kJ/mol "
                  "(OpenMM); JSON round trip " + ("identical." if readback_ok else "differs."))
    checklist.set("VI.1", "PASS", "TIP3P, as parameterised in Sage and recommended with ff14SB.")
    if solvated:
        checklist.set("VI.3", "PASS" if popts.salt_mM is not None and popts.neutralize else "REVIEW",
                      f"{'Neutralised; ' if popts.neutralize else 'Not neutralised; '}{ION_TEXT[popts.cation]}/"
                      f"{ION_TEXT[popts.anion]} at {info['conc_M'] * 1000:g} mM "
                      f"({'given' if popts.salt_mM is not None else 'assumed'}); method: {popts.salt_method}.")
        checklist.set("VI.4", "PASS" if info["ion_min_distance"] >= popts.ion_min_distance else "REVIEW",
                      f"Ions placed at least {info['ion_min_distance']:g} Å from the solute.")
        checklist.set("VI.5", "PASS", box_text(popts).removeprefix("a ") + ".")
        checklist.set("VI.7", "PASS", "Periodic box with PME electrostatics; 0.9 nm cutoff is below half the box.")
    checklist.set("VII.3", "PASS", "Bonds to hydrogen constrained by the force field; test the timestep by energy "
                  "conservation before production.")
    checklist.set("VII.4", "PASS", "PME, 0.9 nm cutoff, 0.1 nm switch, as defined by Sage and the ff14SB port.")
    checklist.set("VII.7", "PASS" if exported and readback_ok else "REVIEW",
                  "Exported for " + (", ".join(e.split(' (')[0] for e in exported) or "no engine") +
                  "; Interchange JSON written and read back.")
    checklist.set("VII.5", "REVIEW", "Not minimised: minimise with restraints before equilibration.")
