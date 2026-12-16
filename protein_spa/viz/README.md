# spa_viz: structure review for protein-spa

One set of structure-review tools that you can reach three ways:

| Front end | Start it with | Use it for |
|---|---|---|
| **Browser GUI** | `spa-viz gui structure.pdb [--traj run.dcd]` | Looking at a system yourself: triage list, Mol* viewer, playback, previews, reviews, analysis, export |
| **MCP server** | `python -m protein_spa.viz mcp` (registered in `.mcp.json`) | Letting Claude (or any MCP client) triage, render, review and analyse |
| **MCP App** | the `show_structure` tool | The same viewer shown inline in hosts that render MCP Apps |

All three run the same code: a single page (`assets/gui/`) over a shared operation layer (`backend.py`).

## What it does

* **Triage** (`triage_structure`) flags what to inspect before preparation: chain gaps, missing heavy atoms,
  alternate locations, partial occupancy, ligands/lipids/ions, clashes, metal sites and *empty* Cys/His clusters
  (e.g. an AlphaFold Zn site with no Zn), disulfides, low pLDDT or high B-factors. Each finding has a severity
  (action / review / info), a checklist ID (`protein_prep_checklist.pdf`) and a provenance tag
  ([D] stated in Hahn/Mey/Braun, [I] inference, [G] general practice). Findings are prompts to inspect, not diagnoses.
* **Viewer**: Mol* with colouring by chain, pLDDT (AlphaFold bands), B-factor, secondary structure, hydrophobicity,
  residue or element. Clicking a finding highlights its atoms (magenta) and residues (sticks) and zooms in.
  The confidence chart is clickable per residue. DCD playback streams frames from the server, with optional
  wrapping into the box and backbone superposition.
* **Previews** (`render_structure_preview`): headless PyMOL PNGs. Styles: `overview`, `confidence`, `finding`
  (pass a `finding_id`), `ligand_site`, `system_box`; views: front, side, top.
* **Visual review** (`register_visual_review`): a JSON record of what a person or multimodal model saw, pinned to
  the image's SHA-256. A failed check or a `needs_attention` / `blocked` verdict means: ask the user before continuing.
* **Trajectory checks** (`analyze_trajectory`): backbone RMSD to frame 0, radius of gyration and per-residue RMSF,
  written as CSV + PNG.
* **Export** (`export_viewer_page`): one self-contained HTML file with the structure, sampled frames (kept under a
  byte budget) and the triage list.

## Install

```bash
conda env create -p /path/to/envs/spa-viz -f environment.yml   # from the repo root
conda activate /path/to/envs/spa-viz
python -m playwright install chromium                           # only for the browser tests
```

On titan the environment already exists: `/storage/storage1/sayoub/conda_envs/spa-viz`.

## Browser GUI

```bash
spa-viz gui protein_spa/tests/data/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb --port 8765
```

It prints a URL such as `http://127.0.0.1:8765/<token>/`. The server listens on 127.0.0.1 only. From a laptop:

```bash
ssh -N -L 8765:127.0.0.1:8765 you@titan.cl.csun.edu     # keep it open, then open the URL locally
```

* `--root DIR` (repeatable) sets which folders the GUI may open files from. The default is the current folder
  plus the folder of the structure given.
* Generated files go to `$SPA_VIZ_OUTPUT`, default `./spa_viz_output/{previews,reviews,analysis,exports,downloads}`.
* `SPA_VIZ_TOKEN` fixes the token, so a bookmarked URL survives restarts. The default is a new random token each start.

## MCP server

`.mcp.json` registers the server for Claude Code in this repo. It starts the server with `$SPA_VIZ_PYTHON`,
or with plain `python` when that is not set. Set it to the Python of the environment the tools are installed
in, or the server fails to start (`Connection closed`), because the `python` first on your PATH usually has no
`mcp` package:

```bash
conda activate protein-spa
export SPA_VIZ_PYTHON=$(which python)   # before starting `claude` in this repo
```

Tools: `triage_structure`, `render_structure_preview` (returns the PNGs as images), `register_visual_review`,
`list_visual_reviews`, `analyze_trajectory`, `export_viewer_page`, `open_gui` (starts the GUI inside the server
process and returns its URL), and `show_structure` (MCP App). `viewer_rpc` is the viewer's private channel and is
hidden from the model where the host supports that.

The **MCP App** resource is `ui://protein-spa/viewer.html` (`text/html;profile=mcp-app`). It declares
`cdn.jsdelivr.net` as a resource domain for Mol*. In hosts that do not render MCP Apps, `show_structure` still
opens a session and says to use `open_gui`.

## Command line

```bash
spa-viz triage FILE.pdb [--max-findings N | --full]
spa-viz preview FILE.pdb --style finding --finding empty_metal_site-1 --views front side
spa-viz review IMAGE.png --verdict needs_attention --reviewer human --check flagged_site=fail --summary "..."
spa-viz analyze TOP.pdb RUN.dcd [--timestep-ps 10]
spa-viz export FILE.pdb [--traj RUN.dcd] [--max-frames 200] [--max-mb 8]
```

Every command prints JSON. Errors come back as `{"success": false, "error_code", "message", "hints"}`.

## Security model

The GUI reads files and runs PyMOL for whoever can reach it:

* It binds to 127.0.0.1 only, and every URL sits under a random capability token.
* The Host header must be loopback (DNS-rebinding guard). API calls must be same-origin JSON POSTs.
* Files are opened only under `--root` folders. Only generated PNG/JSON/CSV/HTML files under the output folder are
  served, and exported HTML is served sandboxed.
* The CSP allows scripts only by nonce plus `cdn.jsdelivr.net`. It needs `'unsafe-eval'` because Mol* 5.13
  evaluates code while it starts up.

Treat the URL like a password on shared machines.

## Limitations

* Viewer and triage read PDB format only (no mmCIF), and only the first model. Trajectories must be DCD files that
  match the PDB atom for atom.
* Mol* 5.13.0 loads from jsDelivr, pinned by an SRI hash, so the browser needs to reach that CDN. Nothing is vendored.
* The MCP App has been tested in a simulated sandboxed host (`tests/test_browser.py`), not yet inside Claude
  Desktop or claude.ai. A host whose CSP forbids `eval` cannot run Mol*.
* Triage is heuristic: it finds things worth a look and makes no decisions. Previews cannot show protonation states,
  charges or parameters.

## Tests

```bash
pytest -q                                  # 22 tests; builds a 20-frame solvated MD fixture with OpenMM (~30 s)
SPA_VIZ_FIXTURES=/path/with/sap_traj.dcd pytest -q   # reuse an existing fixture
SPA_VIZ_SHOTS=/tmp/shots pytest tests/test_browser.py # also save screenshots
```

Browser tests use headless Chromium with SwiftShader WebGL and skip when Playwright/Chromium is missing.

## Credit

The design takes ideas from [MDClaw](https://github.com/matsunagalab/mdclaw) (MIT): host-side trajectory streaming
into Mol*, PyMOL preview styles, a self-contained viewer page, and a visual-review record. The code here was written
separately for protein-spa and is organised around structure triage, so every view can jump to a flagged atom set.
No MDClaw files are copied.
