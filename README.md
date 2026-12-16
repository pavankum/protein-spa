# protein-spa
Where proteins get cleaned, hydrated, and relaxed.

:)

![A ribbon-diagram protein in a straw hat and sunglasses, reclining on a beach lounger at sunset with a glass of water; the Balboa Pier, a Newport Beach lifeguard tower and Catalina Island are behind it](docs/newport-beach.svg)

`protein-spa` prepares a protein, or a protein–ligand complex, for molecular dynamics. Give it a PDB ID, a PDB file or an mmCIF file. Each step follows the [protein preparation checklist](protein_prep_checklist.pdf), which is based on Hahn et al. 2022, Mey et al. 2020 and Braun et al. 2019. Every change made to the structure is written to a short change log.

![protein-spa workflow: input, assessment, protein and ligand preparation, assembly and audit, solvation, OpenFF parametrization and export](docs/workflow.svg)

**How it works.** The tool first assesses the deposited structure without changing it (stage 1). It then prepares the protein and the ligands separately (2a, 2b). It assembles them and checks the result against ff14SB (3), solvates the system (4), parametrizes it with OpenFF Interchange (5) and exports it (6). Decisions that need judgement are listed under "Needs your review" in the change log instead of being settled silently. Examples are an alternate conformer near the ligand, an uncertain protonation state, or a capped chain end near the site.

**Status:** early development. Read the change log and checklist report of every run before using its output.

## Quick start

```bash
mamba env create -f environment.yml
conda activate protein-spa
export OE_LICENSE=~/.oe_license.txt   # optional: enables the OpenEye Spruce backend

python -m protein_spa inspect 9GNO                  # assess only; changes nothing
python -m protein_spa prep 9GNO --ph 7.5 --salt 150 --engines openmm,gromacs
```

Without an OpenEye licence, the open-source backend (PDBFixer and OpenMM) is used. `python -m protein_spa prep --help` lists every option.

Settings can also come from a JSON file, with `--config FILE`; `protein_spa/data/prep_input.json` shows the format and every field it understands. Options given on the command line win over the file, and every field of the file is reported in the change log as applied, overridden, cross-checked or not supported.

### Re-refining the structure first (optional)

`--rerefine` refines an X-ray entry again, against the diffraction data deposited with it, before anything else is done. It needs your own [Phenix](https://phenix-online.org) installation:

```bash
source <phenix folder>/phenix_env.sh
python -m protein_spa prep 4W53 --rerefine
```

The method is "refinement 1" of [OpenADMET/pxr_xtal_re-refinement](https://github.com/OpenADMET/pxr_xtal_re-refinement) (Apache-2.0), except that the deposited R-free set is kept so that R-free before and after can be compared. Re-refinement does not always help: OpenADMET kept the original deposition for 20 of their 64 structures. The change log gives both R-free values and asks you to review the result; the refined model, new map and Phenix logs are in `<name>_prep/input/rerefine/`.

It is slow (15 minutes on 8 cores for 4W53, a 164-residue protein), and it does not work for entries without deposited data or with ligand codes longer than three characters.

## Outputs

`prep` writes these files to `<name>_prep/`:

| File | Contents |
|---|---|
| `<name>_prep_log.md` | Change log: every change on one line, with its checklist item |
| `<name>_checklist.md` | Status of every checklist item: PASS, REVIEW, ACTION, UNKNOWN or N/A |
| `<name>_prepared.pdb`, `<name>_prepared.cif` | The prepared complex |
| `<name>_protein.pdb` | The protein only |
| `<name>_<ligand>_<chain><number>.sdf` | Each ligand, with bond orders and hydrogens |
| `<name>_system.pdb` | The solvated system that was parametrized |
| `<name>_interchange.json` | The OpenFF Interchange; reload it with `Interchange.model_validate_json` |
| `<name>_openmm_system.xml`, `<name>.top`, `<name>.prmtop`, … | Engine files for each engine named in `--engines` |
| `<name>_prep_report.json` | Every decision, the input checksum, the options and the software versions |

## Where things are

All code lives in `protein_spa/`:

| Path | Contents |
|---|---|
| `protein_spa/*.py` | The preparation pipeline, its shared checks (`checks.py`), vocabularies (`chem.py`) and helpers (`util.py`) |
| `protein_spa/viz/` | Structure review: triage, Mol* GUI, MCP server and MCP App (`spa-viz`) |
| `protein_spa/data/` | `prep_input.json`, an example settings file for `--config` |
| `protein_spa/tests/` | Tests, test structures (`data/pdb_tests/`) and saved results (`results/`) |
| `protein_spa/hackathon/` | The hackathon team template (copied from beta-sheet/AI-hackathon-resources): demo app, merge queue and challenge tasks |

## Structure review tools (`spa_viz`)

A browser GUI, an MCP server and an MCP App for looking at structures before and during preparation:
triage findings tied to the [protein preparation checklist](protein_prep_checklist.pdf), a Mol* viewer
with pLDDT/B-factor colouring and trajectory playback, PyMOL previews, visual-review records,
RMSD/Rg/RMSF checks and standalone HTML export.

```bash
spa-viz gui protein_spa/tests/data/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb   # prints a 127.0.0.1 URL

export SPA_VIZ_PYTHON=$(which python)   # the MCP server in .mcp.json needs this; set it before `claude`
```

Both tools share the `protein-spa` environment above. See [protein_spa/viz/README.md](protein_spa/viz/README.md)
for the MCP setup, CLI, security model and limitations.
