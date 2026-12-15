# protein-spa
Where proteins get cleaned, hydrated, and relaxed.

:)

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

## Structure review tools (`spa_viz`)

A local website for looking at structures before and during preparation: triage findings tied to the
[protein preparation checklist](protein_prep_checklist.pdf), a Mol* viewer with pLDDT/B-factor colouring
and trajectory playback, PyMOL previews, visual-review records, RMSD/Rg/RMSF checks and standalone HTML
export. The same code also runs as an MCP server and an MCP App for coding agents.

### Run it on your own laptop

```bash
git clone <this repo> && cd protein-spa
./spa-viz
```

That is the whole setup. On first use the launcher creates a local `.venv` and installs the viewer
into it; the viewer needs **numpy and the standard library only**, so no conda environment and no
`mcp` package are required to look at structures. Your browser opens on the page.

Give it any structure you have:

* **drop a file on the page**, or use *From this computer* in the Open tab — any `.pdb`/`.ent`, plus a
  `.dcd` to play it back. The file is copied into `spa_viz_output/uploads/` and opened;
* **a path on the command line**: `./spa-viz /anywhere/on/this/machine/model.pdb`;
* **a PDB ID**: type it in the Open tab and press Fetch (downloads from RCSB);
* **browse** the folders the server is allowed to read (`--root DIR`, repeatable; the default is the
  working folder plus the folder of any file you named).

Optional extras, when you need them:

```bash
./spa-viz setup --full        # trajectory playback, RMSD/Rg/RMSF plots, and the MCP server
```

PyMOL previews additionally need `pymol-open-source`, which comes from the conda environment above.

### Other ways in

```bash
./spa-viz triage structure.pdb         # JSON on stdout; also preview, review, analyze, export
./spa-viz export structure.pdb         # one self-contained HTML file you can send to someone
./spa-viz mcp                          # MCP server on stdio (registered in .mcp.json)
```

`./spa-viz` picks the Python itself (`$SPA_VIZ_PYTHON`, `./.venv`, `./envs/spa-viz`,
`~/conda_envs/spa-viz`, or the active environment), so nothing has to be activated first. A path as the
first argument means `gui <path>`. Inside an activated environment, the installed `spa-viz` command and
`python -m protein_spa.viz` do the same.

See [protein_spa/viz/README.md](protein_spa/viz/README.md)
for the MCP setup, CLI, security model and limitations.
