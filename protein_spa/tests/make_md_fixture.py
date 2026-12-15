"""Build a tiny solvated MD fixture (topology PDB + DCD) for the protein_spa.viz tests.

PIAS1 SAP domain (AlphaFold model residues 1-65, pLDDT ~90), hydrogens added
at pH 7, TIP3P box with 0.15 M NaCl, minimised, then 20 frames of NVT MD.
This is a test fixture, not a prepared system: no protonation review, no
equilibration protocol. Usage: python protein_spa/tests/make_md_fixture.py OUTDIR
"""

import sys
from pathlib import Path

import openmm as mm
import openmm.app as app
import openmm.unit as u
from pdbfixer import PDBFixer

ROOT = Path(__file__).resolve().parents[2]  # repository root
SOURCE = ROOT / "protein_spa/tests/data/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb"


def main(outdir: str) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    fixer = PDBFixer(filename=str(SOURCE))
    chain = list(fixer.topology.chains())[0]
    drop = [r for r in chain.residues() if int(r.id) > 65]
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.delete(drop)
    fixer.topology, fixer.positions = modeller.topology, modeller.positions
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.0)
    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.addSolvent(ff, padding=1.0 * u.nanometer, ionicStrength=0.15 * u.molar)
    system = ff.createSystem(modeller.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * u.nanometer,
                             constraints=app.HBonds)
    integrator = mm.LangevinMiddleIntegrator(300 * u.kelvin, 1 / u.picosecond, 0.002 * u.picoseconds)
    integrator.setRandomNumberSeed(7)
    sim = app.Simulation(modeller.topology, system, integrator, mm.Platform.getPlatformByName("CPU"))
    sim.context.setPositions(modeller.positions)
    sim.minimizeEnergy(maxIterations=200)
    sim.context.setVelocitiesToTemperature(300 * u.kelvin, 7)
    state = sim.context.getState(getPositions=True)
    with open(out / "sap_topology.pdb", "w") as fh:
        app.PDBFile.writeFile(sim.topology, state.getPositions(), fh, keepIds=True)
    sim.reporters.append(app.DCDReporter(str(out / "sap_traj.dcd"), 50))
    sim.step(1000)
    print(f"{out}/sap_topology.pdb atoms={sim.topology.getNumAtoms()} frames=20")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).with_name("_fixtures")))
