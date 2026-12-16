"""Command line: `protein-spa prep` and `protein-spa inspect`."""

from __future__ import annotations

import argparse
import sys
from dataclasses import asdict
from pathlib import Path

from . import config
from .pipeline import DEFAULT_PH, Options, analyse, run

# Command-line flags and the Options field each one sets. A flag given explicitly wins over the file.
_FLAG_TO_OPTION = {
    "--ph": "ph", "--salt": "salt_mM", "--chains": "chains", "--assembly": "assembly",
    "--ligand": "ligand", "--keep": "keep", "--remove": "remove", "--waters": "waters",
    "--predicted": "predicted", "--plddt-cutoff": "plddt_cutoff", "--site-cutoff": "site_cutoff",
    "--outdir": "outdir", "-o": "outdir", "--name": "name", "--backend": "backend",
    "--max-loop": "max_loop", "--no-loops": "build_loops", "--pka-margin": "pka_margin",
    "--ligand-protonation": "ligand_protonation", "--residue-names": "residue_names",
    "--no-parametrize": "parametrize", "--engines": "engines", "--solvate": "solvate",
    "--padding": "padding_nm", "--box-shape": "box_shape", "--salt-method": "salt_method",
    "--ion-distance": "ion_min_distance", "--ligand-ff": "ligand_ff", "--protein-ff": "protein_ff",
    "--charge-method": "charge_method", "--seed": "seed",
}



def _common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--config", type=Path,
                   help="settings file to read (see protein_spa/data/prep_input.json for the format); "
                        "without it only the command-line options and the built-in defaults are used")
    p.add_argument("source", help="PDB ID (downloaded from the RCSB), or a .pdb/.ent/.cif file (optionally .gz)")
    sel = p.add_argument_group("selection (checklist Part I)")
    sel.add_argument("--chains", help="comma-separated chains to keep (after assembly generation)")
    sel.add_argument("--assembly", default="auto",
                     help="biological assembly to build: 'auto' (the first one defined), a name, or 'none' "
                          "for the deposited chains (default: auto)")
    sel.add_argument("--ligand", help="ligand of interest: RES, CHAIN:RES:NUM, CHAIN:NUM, or 'none' for apo "
                                      "(default: the largest drug-like group, flagged for review)")
    sel.add_argument("--keep", default="", help="comma-separated residue names to keep regardless of defaults")
    sel.add_argument("--remove", default="", help="comma-separated residue names to remove regardless of defaults")
    sel.add_argument("--waters", choices=("all", "site", "none"), default="all",
                     help="crystallographic waters to keep (default: all, as [1] recommends)")
    sel.add_argument("--predicted", choices=("auto", "yes", "no"), default="auto",
                     help="treat the input as a predicted model (pLDDT in the B-factor column)")
    sel.add_argument("--plddt-cutoff", type=float, default=70.0,
                     help="predicted models: remove residues below this pLDDT (default: 70)")
    cond = p.add_argument_group("assay conditions (I.3)")
    cond.add_argument("--ph", type=float, help=f"assay pH (default: {DEFAULT_PH}, recorded as an assumption)")
    cond.add_argument("--salt", type=float, dest="salt_mM", help="assay salt concentration in mM (recorded)")
    cond.add_argument("--temperature", type=float, help="assay temperature in K (recorded)")
    lig = p.add_argument_group("ligand chemistry (Part IV)")
    lig.add_argument("--ligand-smiles", help="reference SMILES for the ligand of interest (instead of the CCD)")
    lig.add_argument("--target-smiles", help="SMILES of the ligand to be simulated, for the similarity check (II.14)")
    p.add_argument("--site-cutoff", type=float, default=6.0,
                   help="Å from the ligand counted as the binding site (default: 6)")
    p.add_argument("--near-cutoff", type=float, default=8.0,
                   help="Å from the ligand for completeness checks (default: 8)")
    p.add_argument("--offline", action="store_true",
                   help="no network: no downloads, validation reports or CCD lookups")
    p.add_argument("-o", "--outdir", type=Path, help="output directory (default: ./<name>_prep)")
    p.add_argument("--name", help="prefix for output files (default: PDB ID or file stem)")


def _options(args) -> Options:
    def split(text):
        return tuple(x.strip().upper() for x in (text or "").split(",") if x.strip())

    stem = Path(args.source).name.split(".")[0] if Path(args.source).exists() else args.source.upper()
    name = args.name or stem
    return Options(
        source=args.source, outdir=args.outdir or Path(f"{name}_prep"), name=name,
        backend=getattr(args, "backend", "auto"), ph=args.ph, salt_mM=args.salt_mM,
        temperature=args.temperature, ligand=args.ligand, ligand_smiles=args.ligand_smiles,
        target_smiles=args.target_smiles, keep=split(args.keep), remove=split(args.remove),
        chains=tuple(c.strip() for c in (args.chains or "").split(",") if c.strip()), assembly=args.assembly,
        waters=args.waters, build_loops=not getattr(args, "no_loops", False),
        max_loop=getattr(args, "max_loop", 15), plddt_cutoff=args.plddt_cutoff, predicted=args.predicted,
        site_cutoff=args.site_cutoff, near_cutoff=args.near_cutoff,
        pka_margin=getattr(args, "pka_margin", 1.0),
        ligand_protonation=getattr(args, "ligand_protonation", "auto"),
        residue_names=getattr(args, "residue_names", "amber"), offline=args.offline,
        rerefine=getattr(args, "rerefine", False), parametrize=not getattr(args, "no_parametrize", True),
        engines=tuple(e.strip().lower() for e in getattr(args, "engines", "openmm").split(",") if e.strip()),
        solvate=getattr(args, "solvate", "auto"), padding_nm=getattr(args, "padding", 1.0),
        box_shape=getattr(args, "box_shape", "cube"), salt_method=getattr(args, "salt_method", "neutralize"),
        ion_min_distance=getattr(args, "ion_distance", 5.0),
        ligand_ff=getattr(args, "ligand_ff", "openff-2.2.1.offxml"),
        protein_ff=getattr(args, "protein_ff", "ff14sb_off_impropers_0.0.4.offxml"),
        charge_method=getattr(args, "charge_method", "auto"), seed=getattr(args, "seed", 0))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        prog="protein-spa", allow_abbrev=False,  # an abbreviated flag used to be accepted, then ignored
        description="Checklist-driven preparation of protein structures for MD, with a change log.")
    sub = parser.add_subparsers(dest="command", required=True)

    prep = sub.add_parser("prep", allow_abbrev=False,
                          help="prepare a structure and write the prepared files, change log and report")
    _common(prep)
    build = prep.add_argument_group("building (Part III)")
    build.add_argument("--backend", choices=("auto", "spruce", "openmm"), default="auto",
                       help="auto: OpenEye Spruce if licensed (via OE_LICENSE), otherwise PDBFixer + OpenMM")
    build.add_argument("--max-loop", type=int, default=15,
                       help="build internal gaps up to this many residues; longer ones are capped (default: 15)")
    build.add_argument("--no-loops", action="store_true", help="never build missing loops; cap every gap")
    build.add_argument("--pka-margin", type=float, default=1.0,
                       help="flag residues whose PROPKA pKa is this close to the pH (default: 1.0)")
    build.add_argument("--ligand-protonation", choices=("auto", "openeye", "none"), default="auto",
                       help="auto: OpenEye reasonable protomer when available, otherwise the CCD form")
    build.add_argument("--residue-names", choices=("amber", "pdb"), default="amber",
                       help="write HID/HIE/HIP/ASH/GLH/LYN/CYX/CYM (amber) or parent names (pdb)")

    prep.add_argument("--rerefine", action="store_true",
                      help="first re-refine the crystal structure against its deposited data with Phenix, which must "
                           "be on the PATH (slow: many minutes, longer for large structures)")

    par = prep.add_argument_group("parametrization with OpenFF Interchange (Parts V-VII)")
    par.add_argument("--no-parametrize", action="store_true", help="stop after preparation")
    par.add_argument("--engines", default="openmm",
                     help="comma-separated exports: openmm, gromacs, amber, lammps (default: openmm). "
                          "The Interchange JSON is always written.")
    par.add_argument("--solvate", choices=("auto", "yes", "no"), default="auto",
                     help="water box: auto (yes unless the entry looks like a membrane protein)")
    par.add_argument("--padding", type=float, default=1.0, help="solvent padding in nm (default: 1.0)")
    par.add_argument("--box-shape", choices=("cube", "dodecahedron", "octahedron"), default="cube")
    par.add_argument("--salt-method", choices=("neutralize", "sltcap"), default="neutralize",
                     help="neutralise then add salt (default), or SLTCAP for highly charged solutes")
    par.add_argument("--ion-distance", type=float, default=5.0,
                     help="minimum distance (Å) of added ions from the solute (default: 5)")
    par.add_argument("--ligand-ff", default="openff-2.2.1.offxml", help="SMIRNOFF force field for ligands/water/ions")
    par.add_argument("--protein-ff", default="ff14sb_off_impropers_0.0.4.offxml",
                     help="SMIRNOFF protein force field (default: OpenFF port of ff14SB)")
    par.add_argument("--charge-method", choices=("auto", "am1bccelf10", "am1bcc", "nagl"), default="auto",
                     help="ligand charges: auto = OpenEye AM1-BCC-ELF10, then AmberTools AM1-BCC, then NAGL")
    par.add_argument("--seed", type=int, default=0, help="random seed for ion placement and loop building")

    insp = sub.add_parser("inspect", allow_abbrev=False,
                          help="assess the structure and list its components without changing it")
    _common(insp)

    argv = list(sys.argv[1:] if argv is None else argv)
    args = parser.parse_args(argv)
    opts = _options(args)
    if args.config:
        try:
            opts = _apply_config(args, opts, _given(argv))
        except (ValueError, OSError) as exc:
            print(f"protein-spa: error: {exc}", file=sys.stderr)
            return 2
    try:
        if args.command == "inspect":
            return _inspect(opts)
        result = run(opts)
    except (ValueError, RuntimeError) as exc:
        print(f"protein-spa: error: {exc}", file=sys.stderr)
        return 2
    paths = result["paths"]
    review = len(result["log"].section("review"))
    print(f"Prepared {opts.name} in {opts.outdir}/")
    for key in ("complex_pdb", "protein_pdb", "log", "checklist", "report", "interchange_json", "system_pdb"):
        if key in paths:
            print(f"  {key:16s} {paths[key]}")
    for key, p in paths.items():
        if key.startswith("sdf_"):
            print(f"  {'ligand':16s} {p}")
        elif key.split("_")[0] in ("openmm", "gromacs", "amber", "lammps"):
            print(f"  {key:16s} {p}")
    print(f"{review} item(s) need your review: see {paths['log'].name}")
    return 0


def _given(argv) -> set:
    """Option fields named on the command line; they win over the settings file."""
    given = {"source"}
    for token in argv:
        flag = token.split("=", 1)[0]
        if flag not in _FLAG_TO_OPTION and flag[:1] == "-" and flag[:2] != "--":
            flag = flag[:2]  # a short option may be joined to its value: -omine
        if flag in _FLAG_TO_OPTION:
            given.add(_FLAG_TO_OPTION[flag])
    return given


def _apply_config(args, opts: Options, given: set) -> Options:
    """Merge the settings file into ``opts``; the file's own decisions and warnings travel with the options."""
    path = Path(args.config)
    if not path.is_file():
        raise ValueError(f"settings file not found: {path}")
    result = config.apply(path, opts, given)
    result.options.extra["config"] = {"path": str(result.path),
                                      "settings": [asdict(x) for x in result.settings],
                                      "warnings": list(result.warnings)}
    return result.options


def _inspect(opts: Options) -> int:
    ctx = analyse(opts)
    print(f"# {ctx.meta.name}: {ctx.meta.title}\n")
    print(f"Method {ctx.meta.method or 'unknown'}; resolution "
          f"{ctx.meta.resolution if ctx.meta.resolution else 'n/a'} Å; predicted model: {ctx.meta.predicted}\n")
    print("## Components and default decisions\n")
    print("| Component | Kind | Heavy atoms | Å to ligand | Decision | Reason |")
    print("|---|---|---|---|---|---|")
    waters = [c for c in ctx.comps if c.kind == "water"]
    for c in ctx.comps:
        if c.kind == "water":
            continue
        dist = "" if c.dist is None else f"{c.dist:.1f}"
        print(f"| {c.label} | {c.kind} | {c.n_heavy} | {dist} | {c.decision} | {c.reason} |")
    if waters:
        print(f"| {len(waters)} waters | water | | | {waters[0].decision} | {waters[0].reason} |")
    print("\n## Checklist (assessment only)\n")
    for item, (status, finding) in ctx.checklist.resolved().items():
        if item.startswith(("I.", "II.")):
            print(f"- {item} {status}: {finding}")
    reviews = ctx.log.section("review")
    if reviews:
        print("\n## Needs your review\n")
        for e in reviews:
            print(f"- {e.text} [{', '.join(e.items)}]")
    print("\nOverride decisions with --ligand, --keep, --remove, --chains, then run `protein-spa prep`.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
