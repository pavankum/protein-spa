# Handoff: `spa_viz` (structure-review GUI + MCP server)

Written 2026-12-14 on titan, so the work can continue on a local machine.

## The goal

> Take the visualizer tools [from MDClaw] and incorporate them in this repo, on a new branch. Make a GUI-like MCP
> that incorporates all these different features.

Constraints from the user:

* **Adapt MDClaw, don't copy it.** MDClaw (`AI-hackathon-resources/mdclaw/`) is a design reference only. All code in
  `spa_viz/` is original, MDClaw is credited in `spa_viz/README.md`, and no MDClaw files or vendored Mol* are in the repo.
* Work on branch `feature/spa-viz-mcp`. Never push to `main`. Commit and push only when asked.

## Where it stands

**Branch `feature/spa-viz-mcp`. Nothing is committed yet**: everything below is untracked or modified in the working tree.

| Part | File(s) | State |
|---|---|---|
| Triage (gaps, missing atoms, altlocs, clashes, metal / empty Cys-His sites, disulfides, pLDDT/B) | `spa_viz/triage.py` | done, tested on PIAS1, 6V01, 8J01 |
| Display model + DCD frame streaming, wrap, superpose, finding→atom mapping | `spa_viz/view.py` | done, tested |
| PyMOL previews (overview, confidence, finding, ligand_site, system_box) | `spa_viz/preview.py` | done; images inspected by eye |
| Visual-review records (SHA-256 pinned) | `spa_viz/review.py` | done, tested |
| RMSD / Rg / RMSF | `spa_viz/analysis.py` | done, tested |
| Self-contained HTML export with byte budget | `spa_viz/export.py` | done, tested (also opened in a browser) |
| Shared operation layer, path confinement | `spa_viz/backend.py` | done, tested |
| Browser GUI server (127.0.0.1, token, CSP) | `spa_viz/gui.py` | done, tested in headless Chromium |
| MCP server (stdio) + MCP App resource | `spa_viz/mcp_server.py` | done; real stdio protocol test passes |
| Page used by GUI, MCP App and export | `spa_viz/pages.py`, `spa_viz/assets/gui/*` | done |
| CLI (`spa-viz gui/mcp/triage/preview/review/analyze/export`) | `spa_viz/__main__.py` | done |
| Packaging and config | `pyproject.toml`, `environment.yml`, `.mcp.json`, `.gitignore` | done |
| Docs | `spa_viz/README.md`, section added to `README.md` | done |
| Tests | `tests/` (22 tests) | passing on titan; see below |

**Test results on titan:** 22 tests passed (`pytest -q`, about 60 s, including building the MD fixture with OpenMM).
They cover:

* the core functions on PIAS1, 6V01 and 8J01;
* backend confinement;
* GUI HTTP security (wrong token → 404, foreign Host → 421, cross-origin POST → 403, non-JSON → 415);
* the MCP server over real stdio using the official SDK client;
* the GUI end to end in headless Chromium: open, findings, colour modes, playback, analysis, export, and the
  exported page;
* the MCP App inside a **simulated** sandboxed host page.

## Open items, most important first

1. **Try the MCP App in a real host.** This is the main untested piece. It has only run inside a test page that
   imitates a host (`tests/test_browser.py::test_mcp_app_in_a_simulated_host`). Check these against the current
   MCP Apps spec (`modelcontextprotocol/ext-apps`):
   * the `protocolVersion` the view sends in `ui/initialize` (`'2026-01-26'` in `assets/gui/app.js`);
   * the tool `_meta` keys (`ui.resourceUri`, plus the legacy `ui/resourceUri`, and `ui.visibility: ["app"]` on
     `viewer_rpc`);
   * the resource `_meta.ui.csp.resourceDomains`.

   **Risk:** Mol* 5.13 calls `eval` at startup. If a host's CSP forbids `'unsafe-eval'`, the inline viewer cannot
   start there; `open_gui` is the fallback.
2. **Use the MCP server from Claude Code locally** (`.mcp.json`; set `SPA_VIZ_PYTHON`, see below). Run the loop
   triage → preview by `finding_id` → `register_visual_review`, and check the tool descriptions read well to the model.
3. **Load the big systems in the GUI.** 6V01 and 8J01 were only triaged, never opened in the viewer.
   Check speed, the findings list (6V01 has about 420 review findings) and the colouring.
4. **Commit and open a PR** from `feature/spa-viz-mcp` once you are happy. In the hackathon repo, use the merge
   queue instead of pushing to `main`.
5. Possible improvements:
   * mmCIF input; most large cryo-EM entries are mmCIF-only, and the "Fetch" button then fails with a 404 hint;
   * XTC trajectories;
   * axis labels on the small SVG charts;
   * a per-finding "render preview" button in the Triage list.

Separate from this goal, the protein-prep task is still pending (see the last section).

## Moving the work to your laptop

The test structures in `AI-hackathon-resources/pdb_tests/` are tracked in git, so a clone includes them.

**Option A, git (cleanest).** Commit the branch on titan and push it, then clone locally:

```bash
# on titan (ask Claude to do this, or run it yourself)
git add .gitignore .mcp.json environment.yml pyproject.toml README.md HANDOFF.md spa_viz tests
git commit -m "Add spa_viz structure-review GUI, MCP server and MCP App"
git push -u origin feature/spa-viz-mcp

# on the laptop
git clone git@github.com:pavankum/protein-spa.git && cd protein-spa && git checkout feature/spa-viz-mcp
```

**Option B, copy without committing.** If `~/titan_ssh` is an sshfs mount of `/storage/storage1/sayoub`:

```bash
rsync -a --exclude __pycache__ --exclude '*.egg-info' --exclude spa_viz_output \
      ~/titan_ssh/protein-spa/ ~/code/protein-spa/
```

## Local setup (macOS)

```bash
cd protein-spa
conda env create -p ./envs/spa-viz -f environment.yml    # conda-forge: python 3.12, mdtraj, pymol-open-source, openmm, pdbfixer
conda activate ./envs/spa-viz
python -m playwright install chromium                     # only for tests/test_browser.py
pytest -q                                                 # 22 tests; builds the MD fixture on first run (~30 s)
```

* `environment.yml` installs the package in editable mode (`pip -e .`), which puts `spa-viz` on PATH.
  After the move to `protein_spa/viz/`, an environment installed before it must be reinstalled
  (`pip uninstall -y spa-viz && pip install -e .`), or the old `spa-viz` script fails with
  `No module named spa_viz`. `./spa-viz` at the repo root works either way.
* **`mcp` must stay at 1.30.0.** A plain `pip install mcp` gave 2.3.0, whose low-level server API is different.
* The browser tests pass `--use-angle=swiftshader` because titan has no GPU. That flag should be harmless on a Mac;
  drop it from `CHROME_ARGS` in `protein_spa/tests/test_browser.py` if WebGL misbehaves.

### Run the GUI (no tunnel needed locally)

```bash
# open the printed http://127.0.0.1:<port>/<token>/ URL (8765, or a free port if that one is taken)
./spa-viz AI-hackathon-resources/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb
```

To try trajectory playback you need a small trajectory: `python protein_spa/tests/make_md_fixture.py protein_spa/tests/_fixtures` writes
`sap_topology.pdb` + `sap_traj.dcd` (PIAS1 residues 1–65, solvated, 20 frames). Open them in the GUI's Open tab.

### Claude Code

`.mcp.json` registers the server; Claude Code asks for approval the first time.

`.mcp.json` runs `./spa-viz mcp`, which resolves the environment itself. Set `SPA_VIZ_PYTHON` only if the
environment is not at `./envs/spa-viz` or `~/conda_envs/spa-viz`:

```bash
export SPA_VIZ_PYTHON="$PWD/envs/spa-viz/bin/python"    # before starting `claude` in the repo
```

### Claude Desktop (to test the MCP App inline)

Add this to `~/Library/Application Support/Claude/claude_desktop_config.json`. Use absolute paths: Desktop does
not start the server in the repo folder, so `--root` and `SPA_VIZ_OUTPUT` must be explicit.

```json
{
  "mcpServers": {
    "protein-spa": {
      "command": "/ABS/PATH/protein-spa/envs/spa-viz/bin/python",
      "args": ["-m", "protein_spa.viz", "mcp", "--root", "/ABS/PATH/protein-spa"],
      "env": {"SPA_VIZ_OUTPUT": "/ABS/PATH/protein-spa/spa_viz_output",
              "PYTHONPATH": "/ABS/PATH/protein-spa"}
    }
  }
}
```

Then ask it to "show AI-hackathon-resources/pdb_tests/PIAS1/AF-O75925-F1-model_v6.pdb with show_structure".

## How the code fits together

```
spa_viz/
  triage.py      read_pdb() + triage_structure(): findings {id, category, severity, title, detail, atoms (file order),
                 checklist, provenance, center, radius} + confidence {kind plddt|bfactor, per_residue, bins, segments}
  view.py        StructureView: what the browser shows (hides solvent for MD, one altloc), frame bytes
                 (float32 planar x..y..z, Å), annotate(triage) -> adds shown/context/focus per finding
  preview.py     writes a fixed PyMOL script + params JSON, runs `pymol -cq`; atoms selected by `index` (retain_order)
  review.py      register_visual_review / list_visual_reviews
  analysis.py    analyze_trajectory (mdtraj iterload, chunked)
  export.py      export_viewer_page -> pages.render_page("static", data=...)
  backend.py     Backend.handle(op, args): config, browse, open, session, fetch, structure, frame, residue,
                 preview, review, reviews, analysis, export, file. All path checks live here.
  gui.py         GuiServer (ThreadingHTTPServer): /<token>/, /<token>/api/<op> (POST JSON),
                 /<token>/api/frame (binary), /<token>/files?path=
  mcp_server.py  tool specs, SpaMcp.call(), build_server() (mcp 1.30 lowlevel), run_stdio()
  pages.py       fills index.html placeholders; modes http | mcp-app | static
  assets/gui/    index.html, style.css, viewer-core.js (Mol* wrapper, custom pLDDT/B-factor colour themes),
                 app.js (UI + 3 transports: HTTP fetch, MCP App postMessage, static embedded data)
tests/           conftest.py (md_fixture; SPA_VIZ_FIXTURES reuses one), test_core.py, test_servers.py,
                 test_browser.py, make_md_fixture.py
```

## Gotchas already solved (don't rediscover them)

* **Mol* needs `'unsafe-eval'`** in `script-src`; without it the `molstar` global never appears. Mol* loads from
  jsDelivr with SRI hashes (`_util.py`).
* **The DCD reader (mdtraj's C dcdplugin) writes to stdout.** The MCP server points fd 1 at stderr and keeps a
  private duplicate of stdout for the protocol. The CLI also flushes C stdio (`fflush(NULL)`) before restoring fd 1,
  otherwise the chatter lands in the JSON output.
* **Playwright's `wait_for_function` uses eval**, which the pages' CSP blocks, so the tests poll with `evaluate()`.
  A sandboxed `srcdoc` iframe reports its URL as `about:blank`; find it by name.
* PyMOL's `index` equals file position + 1 only with `retain_order=1`, and only if you select **before** removing
  altlocs.
* Mol* atom selection uses `structure-query.atom-property.core.source-index`, which is the atom's position in the
  PDB text the page loaded. That is why `view.py` maps file indices to "shown" indices.
* Headless Firefox has no WebGL on titan; Chromium + SwiftShader works.
* mdtraj's float32 QCP RMSD of a frame against itself is about 0.005 Å, not 0.
* The OpenMM-built fixture has every B-factor = 0. The confidence panel then says there is no confidence data.

## Things left on titan

* A GUI server on titan port 8765, started from the Claude session; it stops when that session ends.
* Scratch outputs, the fixture and screenshots under `/tmp/claude-3006/...` (temporary; regenerate locally).
* The conda env `/storage/storage1/sayoub/conda_envs/spa-viz` (stays).

## Protein-prep context (the original task this tooling supports)

* Starter system chosen: **PIAS1, AlphaFold model AF-O75925-F1** (`AI-hackathon-resources/pdb_tests/PIAS1/`).
  It was picked before the membrane systems: 6V01 (KCNQ1–KCNE3–CaM, cryo-EM 3.9 Å) and 8J01 (KCNQ2–CaM + CBD +
  PIP2, cryo-EM 3.1 Å).
* PIAS1 facts:
  * 279 of 651 residues have pLDDT ≤ 50. Confident segments: 3–66, 131–157, 162–187, 193–417.
  * Domains: SAP 11–45, PINIT 124–288, SP-RING 320–405.
  * The Zn²⁺ site **C351, H353, C374, C377** is empty in the model.
  * The model has a C399–C402 disulfide, but PIAS1 is nuclear (reducing), so confirm it before keeping CYX.
* Spruce left every His as HID except H442 (HIP), left the Zn-site Cys neutral and added no Zn. ff14SB still
  parameterises that silently (net charge −1). This is the "valid but unintended" case from Braun et al. §4.3.1.
* Proposed next prep step (not started):
  1. Trim to residues 131–417 and cap the new termini.
  2. Add the Zn and set CYM/HIS states for its ligands.
  3. Review the remaining protonation states.
  4. Decide on the C399–C402 disulfide.
* Prep rules: `SKILL.md` and `protein_prep_checklist.pdf` (Hahn 2022, Mey 2020, Braun 2019). Status labels are
  PASS, REVIEW, ACTION and UNKNOWN; provenance tags are [D], [I], [G] and [U].
