# protein-spa
Where proteins get cleaned, hydrated, and relaxed.

:)

## Structure review tools (`spa_viz`)

A browser GUI, an MCP server and an MCP App for looking at structures before and during preparation:
triage findings tied to `protein_prep_checklist.pdf`, a Mol* viewer with pLDDT/B-factor colouring and
trajectory playback, PyMOL previews, visual-review records, RMSD/Rg/RMSF checks and standalone HTML export.

```bash
conda env create -p ./envs/spa-viz -f environment.yml && conda activate ./envs/spa-viz
spa-viz gui AI-hackathon-resources/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb   # prints a 127.0.0.1 URL
```

See [spa_viz/README.md](spa_viz/README.md) for the MCP setup, CLI, security model and limitations.
