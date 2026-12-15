# Learnings so far

Written for the next person — or the next LLM session — picking up `protein-spa`. It records what has been
built, which decisions were deliberate, what is actually verified, and the traps that cost time the first
time round. Read this before changing code, so the same ground is not re-walked.

Current as of commit `fab0748` (2026-12-15). Where a statement has been checked by running something, it
says so; where it is the last known result from an older commit, it says that too.

---

## 1. What the project is

`protein-spa` turns a PDB ID, a PDB file or an mmCIF file into a system ready for molecular dynamics, and
writes down everything it changed. It is checklist-driven: every step maps to an item in
`protein_prep_checklist.pdf` (Parts I–VIII, items `I.1` … `VIII.6`), which is distilled from Hahn et al.
2022, Mey et al. 2020 and Braun et al. 2019.

Two deliverables matter as much as the coordinates:

- **`<name>_prep_log.md`** — a change log: one short bullet per change, each tagged with its checklist item.
- **`<name>_checklist.md`** — every checklist item with a status: PASS, REVIEW, ACTION, UNKNOWN or N/A.

The guiding idea: **a preparation tool cannot settle the hard questions, so it must surface them.** Decisions
needing judgement (histidine tautomers, an alternate conformer near the ligand, a capped end close to the
site, ligand protonation) are listed under "Needs your review" rather than silently resolved. The realistic
goal is a canonical *protocol with provenance and escalation*, not a canonical output.

## 2. Running it

```bash
mamba env create -f environment.yml
conda activate protein-spa
export OE_LICENSE=~/.oe_license.txt      # optional; enables the OpenEye Spruce backend

protein-spa inspect 9GNO                                  # assess only, changes nothing
protein-spa prep 9GNO --no-config --engines openmm,gromacs
pytest -q                                                 # 22 tests, about 2 minutes
```

Without an OpenEye licence the open-source backend (PDBFixer + OpenMM) is used automatically. Pinned
versions in the working environment: OpenFF Toolkit 0.19.1, Interchange 0.5.5, OpenMM 8.6.1, gemmi 0.7.5,
PDBFixer 1.12, PROPKA 3.5.1, RDKit 2026.09.3, OpenEye Toolkits 2026.1.0, `mcp` **pinned at 1.30.0** (the
low-level server API changed in 2.x and `spa_viz` does not work with it).

**Use `--no-config` unless you mean to use the settings file.** See the trap in §7.

## 3. Layout

All code lives under `protein_spa/`. This was a deliberate consolidation (see §4.6).

| Path | Contents |
|---|---|
| `protein_spa/*.py` | The preparation pipeline |
| `protein_spa/viz/` | Structure review: triage, Mol\* GUI, MCP server, MCP App (`spa-viz`) |
| `protein_spa/data/prep_input.json` | The settings-file template, read by default |
| `protein_spa/tests/` | Tests, test structures (`data/pdb_tests/`), saved results (`results/`) |
| `protein_spa/hackathon/` | Team template copied from `beta-sheet/AI-hackathon-resources` @ `222ca97`: demo app, merge queue, challenge tasks |

Pipeline modules, in the order the run uses them:

| Module | Role |
|---|---|
| `sources.py` | Fetch/resolve input, SHA-256 it, pull the wwPDB validation report and CCD SMILES |
| `rerefine.py` | Optional (`--rerefine`): refine the deposited model again with Phenix before anything reads it |
| `structure.py` | Load, describe, select assembly/chains, trim low-pLDDT regions, shared `make_atom`/`subset` |
| `assess.py` | Part II assessment of the **unmodified** input (resolution, R-free, DPI, RSCC, packing, occupancy) |
| `components.py` | Classify every non-polymer group and give each a default keep/remove decision with a reason |
| `clean.py` | Altlocs, microheterogeneity, modified residues, severe clashes, chain-break and terminus analysis |
| `build_openmm.py` / `build_spruce.py` | The two interchangeable backends, plus the geometry-checked loop builder |
| `caps.py` | ACE/NME caps from internal coordinates (open-source backend) |
| `ligand.py` | Bond orders from the CCD, 3D stereochemistry check, protomer proposal, SDF output |
| `protonation.py` | PROPKA run and the state decision for every titratable residue |
| `finalize.py` | Detect what the output *actually* contains, rename to AMBER conventions, order and segment |
| `validate.py` | ff14SB/TIP3P template check in OpenMM, clash list, duplicate atoms |
| `parametrize.py` | Solvate, add ions, OpenFF Interchange, engine exports |
| `checks.py` / `chem.py` / `util.py` | Shared structural checks, residue vocabularies, helpers |
| `changelog.py` | The change log and checklist report |
| `config.py` / `cli.py` | Settings file and command line |

## 4. Decisions taken, and why

### 4.1 The change log is a product, not a side effect
Requested explicitly: *"The prep tool must contain a detailed log of changes made but as concise bullet
points and easy to read and understand."* The format is fixed in
`.claude/skills/protein-prep-checklist/SKILL.md`:

- Header: atoms, residues and net charge **before → after**, plus input checksum, pH, tool versions.
- Sections: **Removed / Added or rebuilt / Changed / Kept on purpose / Needs your review / Tool messages**.
- One change per bullet: what, where, why, distance to the ligand, and `[checklist items]`.
- Bulk operations collapse to one bullet with a count; anything near the ligand gets its own bullet.
- Tool warnings are quoted verbatim; skipped and failed steps get their own bullet.
- Entries are recorded **as the change is made**, never reconstructed afterwards.

`collapse_copies()` in `changelog.py` merges entries that differ only by chain ID and distance, so an
oligomer does not produce four near-identical bullets.

### 4.2 PROPKA owns charge states; Spruce owns tautomers, flips and hydrogen positions
This split was settled by reading the installed OpenEye toolkit's own option descriptions. Spruce's
`OEPlaceHydrogens` optimises a hydrogen-bond network — His tautomers, Asn/Gln/His flips, OH/SH/NH3⁺
orientation — but **no OpenEye option takes a pH or uses a pKa**, so it cannot decide a pH-dependent charge
state. Therefore:

- PROPKA runs at the assay pH and decides ASH/GLH/HIP/LYN/CYM.
- Those residues are given explicit hydrogens and **bypassed** in Spruce's optimiser.
- If Spruce changes a charge state anyway, the PROPKA state is forced back, hydrogens are placed again, and
  the disagreement is written to the change log. For histidine the tautomer with the better hydrogen bond
  is kept.
- Local chemistry overrides PROPKA where PROPKA is blind: disulfide → CYX, metal-coordinating SG → CYM,
  metal-coordinating ring nitrogen → the other tautomer.
- PROPKA runs on the protein **without** the ligand, so ionisable residues within the site cutoff are
  always flagged for review.

### 4.3 States are detected from the output, not assumed from the request
`finalize.detect_states()` reads where the hydrogens actually ended up (and SG–SG distances) and reports
that. If the requested state and the delivered state differ, the log says so. This is what makes
"requested CYS but the output has CYM" findings possible instead of a silently wrong system.

### 4.4 Built loops must pass geometry checks or they are not used
PDBFixer builds missing loops without a template. Each candidate is checked for bond lengths, collapsed
N–O, D-chirality, self-folding and clashes with the environment; it is retried with another seed up to
three times, then abandoned and **both ends are capped instead**, with the reason in the log. Real example
from 9GNO: *"PDBFixer loop failed geometry checks (LYS 6 has D chirality)"*.

### 4.5 Fail loudly, never produce a plausible-but-wrong system
- If the ff14SB template check fails, the protein charge is unknown, so the tool **does not** solvate and
  neutralise; it reports "Not parametrized". (Before this guard, 4W53 was left at +9 instead of neutral.)
- Components without defined chemistry, or ions outside the OpenFF Sage set, stop parametrization with a
  message naming them.
- The Interchange is always written as JSON **and read back**, and both energies compared, to prove the
  file is complete.
- Parametrization failures are logged, never fatal to the preparation: the prepared structure is still
  written.

### 4.6 One package, no duplicate code
Requested as a goal: *"refactor the code so that there is no duplicate code and all the code resides in the
main source directory and all my collaborators work goes into that."* Outcome:

- Collaborator work (`spa_viz`, tests, `prep_input.json`, the hackathon template) moved into
  `protein_spa/` with `git mv`, preserving history.
- Shared logic exists once: `chem.py` (vocabularies, atom rules), `checks.py` (gaps, missing atoms, close
  contacts, disulfides, metal shells, best altloc), `util.py` (hash, JSON, text helpers),
  `structure.make_atom`, `structure.subset`.
- The review triage now calls the **same** `checks.close_contacts` as preparation, so the two tools cannot
  disagree about what a clash is.
- Verified with a real line-similarity scan (pylint `duplicate-code`, 3-line threshold) over the Python,
  and a 4-line identical-window scan over the JavaScript/TypeScript/HTML/CSS — both clean. A name-only
  comparison was tried first and was not good enough; it missed the fifteen duplicated option fields
  between `Options` and `ParamOptions`.
- After the move, a 1SNC run produced a byte-identical change log and identical cap coordinates — that is
  how the refactor was proven behaviour-preserving. **Do this when you refactor: record a baseline first.**

### 4.7 The tool stays general
Standing instruction: *"Do not make the protein prep tool specific to these test cases."* No hard-coded PDB
IDs, chains or residue numbers anywhere. When a test structure fails, fix the underlying rule and express it
as a general rule or a CLI option. The hackathon structures (6V01, 8J01, PIAS1, the challenge tasks) are
test inputs only.

### 4.8 The OpenEye licence is never read
Standing instruction: *"DO NOT READ or store this license but keep an env variable pointing to it."* Code
may only do `os.environ.setdefault("OE_LICENSE", "~/.oe_license.txt")`. Never cat, copy, log or commit it;
`.gitignore` blocks `*oe_license*` and `*.lic`. Checking that the file exists is fine.

### 4.9 Every settings field is accounted for
`config.py` maps each field of `prep_input.json` to one of: **applied**, **overridden** (a command-line flag
won), **cross-check** (compared against the file's own metadata), **default**, **not used** (describes a
step done differently here) or **not supported**. Nothing is silently ignored; "not supported" fields appear
in the change log under "Needs your review" and in the JSON report. Command-line flags always beat the file.

### 4.10 Re-refinement is opt-in, and its result is never trusted silently
`--rerefine` follows "refinement 1" of OpenADMET's `pxr_xtal_re-refinement` (the method they chose for 37 of
their 44 re-refined structures). Decisions:

- **The deposited R-free flags are kept.** The reference script passes `r_free_flags.generate=true`, which makes
  Phenix ignore them and draw a new set, most of which the deposited model was already refined against. On 4W53
  that changed the starting R-free from 0.191 to 0.177. Do not "restore" that setting.
- **"Before" is the R-free after scaling, not the log's `Start R-work` line.** That line precedes bulk-solvent
  correction (R-free 0.635 for 4W53, against 0.191 scaled), so every run would look like a success.
- **gemmi converts the data, not `phenix.cif_as_mtz`**, which fails on 4NY9 and 5R7Y and writes duplicate R-free
  columns for others (5X0R, 6HVI, 7AX8, 7GGZ). Values were identical on the 13 entries where both work.
- **Refined atoms are copied into the deposited structure** rather than reading Phenix's file as the input, so
  the sequence, assemblies and chain labels survive. Phenix puts new waters in a chain `S` that belongs to no
  assembly; they join the nearest protein chain.
- **II.4 and II.6 become UNKNOWN**, because the wwPDB report describes the deposited model.
- **Left out:** "refinement 2" (eLBOW with MOPAC restraints from SMILES; chosen for 7 of 44) and any
  `prep_input.json` field. Ligand codes over three characters (9GNO's `A1INI`) are refused: `ready_set` reads
  only PDB format, and an alias could match another molecule's restraints.

## 5. What is verified, and what is not

**Verified in this session on `fab0748`:**

| Check | Result |
|---|---|
| `pytest -q` | **22 passed**, ~2 min |
| `prep 9GNO --no-config --no-parametrize` | exit 0; **V.1 PASS** (every residue matched an ff14SB/TIP3P template), 7 caps placed, 12 review items |
| `inspect 9GNO` with and without `--no-config` | Different results — see §7.1 |
| `prep_input.json` parses as strict JSON | **No** — trailing comma, line 123 |

**Those 22 tests cover `protein_spa.viz` only.** `test_rerefine.py` (added later) covers the re-refinement step
with stand-ins for Phenix, but still no test exercises the rest of the preparation pipeline. That is exactly why two crashes reached `main` (§6). **The
highest-value contribution right now is a test that runs a small preparation end to end.**

**Per-structure status.** "Older commit" means the result predates the fixes in §6 and has not been re-run.

| Structure | Last known result | When |
|---|---|---|
| **4W53** | Full end-to-end: V.1 PASS, system neutral (−0.000 e), OpenMM + GROMACS exported, Interchange round-trip identical. Committed under `protein_spa/tests/results/4W53/` | current |
| **9GNO** (CDK2) | Preparation passes V.1/V.6 | current |
| **1SNC** | Runs; parametrization stops because its Ca²⁺ has no OpenFF Sage parameters — correct behaviour, not a bug | current |
| **9GNO**, full parametrization | Interchange written, but GROMACS export failed: *"1 validation error for GROMACSAtom"* | older commit |
| **6HVI** (PFKFB3) | Completed with 43 review items, but ff14SB failed on Arg 17 and Interchange failed | older commit |
| **8J01** | Preparation completed, 136 review items; ff14SB failed on Phe 34 | older commit |
| **6V01**, **3ZOV**, **PIAS1** | Crashed on an older commit (`OEPlaceHydrogens` overlap; PROPKA path) — both causes have since been fixed, but these have not been re-run | older commit |

The large generated files (Interchange JSON ≈ 64 MB, OpenMM XML, solvated system, GROMACS `.top`/`.gro`)
are deliberately **not** committed; `protein_spa/tests/results/README.md` gives the command to regenerate.

## 6. Bugs found and fixed — do not reintroduce these

- **Thiol cysteines mislabelled CYM.** The hydrogen-attachment cutoff was 1.25 Å, but an S–H bond is about
  1.3 Å, so cysteines with a hydrogen looked deprotonated. ff14SB has no template for a CYM carrying a
  hydrogen, and the failure cascaded onto neighbouring residues. Sulfur now uses 1.6 Å
  (`finalize.H_BOND_MAX_SULFUR`). The reported symptom pointed at the caps; the caps were fine. **Check the
  numbers before believing the error message.**
- **Overlapping crystal waters ignored.** Two waters 1.43 Å apart gave a starting force of ~2.8 million
  kJ/mol/nm. Now the better-defined one (higher occupancy, then lower B) is kept and the removal logged;
  the force dropped to the normal pre-minimisation ~230 thousand.
- **A loop variable named `name` overwrote the output prefix**, so a 9GNO run wrote `A1INI_*` files. Renamed.
- **An unused-import cleanup removed `AMBIGUOUS_EXCIPIENTS` from `components.py`** while `pipeline.py` still
  used it — every `prep` run crashed, and no test caught it.
- **PROPKA failed with a relative output path** because it chdirs; paths are now resolved first.
- **A bulk rename broke `caps.py`** (`find_atom` → `findmake_atom`). Mechanical sed over a package is a
  recognised hazard here; compile and smoke-test after every such edit.
- **Comparing JSON lists against tuples** made a baseline look changed when it had not. Normalise types
  before declaring a regression.

## 7. Traps

### 7.1 The bundled settings file is an example, and it is on by default
`protein_spa/data/prep_input.json` is read **unless** you pass `--no-config`. It is a template full of
example values, and they apply to whatever structure you run. On 9GNO it:

- removes all 195 crystallographic waters (`waters.mode: within_distance_of_site`, 5 Å) where the default
  keeps them;
- narrows the site cutoff to 5 Å, changing which residues are assessed (II.7 and II.10 flip between PASS
  and REVIEW);
- names binding-site residues `A:HIS:145` and `A:SER:189`, which in 9GNO are Asp and Leu — two spurious
  review items;
- keeps Ca²⁺, which blocks parametrization for structures that have one;
- **has a trailing comma on line 123**, so `json.load` rejects the file. The tool reads it anyway and
  warns, but any other tool will fail on it.

The committed 4W53 reference and all smoke tests used `--no-config` for this reason.

### 7.2 PDB format allows only three characters for a residue name
Modern CCD codes can be five (`A1INI` in 9GNO). PDB output aliases them (`structure.pdb_aliases`) and the
change log records the alias; the mmCIF and SDF keep the real name. Expect alias bullets in the log.

### 7.3 Caps, charges and the force field are coupled
`ff14SB could not parameterise the protein … missing 1 C atom. Is the chain missing a terminal capping
group?` means a segment end was left uncapped or misnamed — not necessarily that capping itself is broken.
When this appears, check which residue, and whether a cap was requested but not placed (the log says
"could not be capped").

### 7.4 Other things that will bite
- Mol\* needs `'unsafe-eval'` in the CSP; without it the viewer never starts.
- mdtraj's DCD reader writes to stdout; the MCP server redirects fd 1 and keeps a private copy for the
  protocol.
- PyMOL's `index` equals file position + 1 only with `retain_order=1`, and only if selection happens before
  altloc removal.
- The viewer and triage read **PDB only** — no mmCIF, first model only.
- `protein_spa/hackathon/` came from a clone that carried its own nested `.git`; it was moved out of the
  tree. Do not re-add a repository inside the source tree.

## 8. Good next tasks

1. **A test that runs a preparation end to end** (4W53 is the fast case) and asserts: ff14SB check passes,
   system is neutral, no overlaps remain. This is the gap that let real crashes ship.
2. **Re-run 6HVI, 8J01, 6V01, 3ZOV and PIAS1** on current `main` and record the results; several of their
   failures may already be fixed.
3. **Fix the GROMACS export failure** seen on 9GNO (`1 validation error for GROMACSAtom`).
4. **Membrane detection** reads the title and keywords only; 8J01 is a channel and may not be recognised.
   A lipid-aware or annotation-based check would be better.
5. **Salt for highly charged solutes** — `parametrize.ion_counts` already implements `neutralize`,
   `neutralize_inclusive` and `sltcap`, but the CLI exposes only the first and third. This is the hook for
   the `kpnb1-prep` challenge (1O6O, charge ≈ −19).
6. **Ligand protonation visualisation** — the CDK2 challenge asks for a way to *see* protomers before
   accepting them; `protein_spa/viz` is the natural home.
7. `mmCIF` input for the viewer, and a per-finding "render preview" button in the triage list.

## 9. Working agreements with the repo owner

- Commit and push only when asked; never push to `main` from a feature branch without being told.
- The merge-queue workflow (`/start`, `/commit`, `/land`) applies to hackathon team repos made from
  `protein_spa/hackathon/` — one person lands at a time, and a pre-push hook enforces it.
- Claim a refactor is safe only with evidence (a recorded baseline, a real similarity scan), not with a
  plausible argument.
- Destructive actions outside the repo need explicit approval.

## 10. Provenance of the checklist

The checklist PDF and `SKILL.md` were produced and source-checked in a separate session: all 17 quotations
verified word for word, ~100 claim-to-page checks, one real citation error found and fixed. A **†** in the
PDF (and `[I]`/`[G]` in `SKILL.md`) marks a statement the cited paper does **not** make — an inference or
general practice. `[D]` marks a direct source recommendation.

Known mis-citation traps, each one found and corrected once already — do not reintroduce them in code
comments, change-log text or reports:

- **Hahn does not discuss B-factors.** Disulfides appear only as a figure label. Treat both as `[G]`/`[I]`;
  `assess.py` already marks the B-factor check "general practice†".
- **Cryo-EM is on Hahn's "not recommended without additional validation" list**, with NMR, homology and
  ML models.
- **The < 2.0 Å resolution figure belongs to a benchmark Hahn cites**, not to Hahn. Hahn's own figure is
  < 3.5 Å, which is what `assess.RESOLUTION_MAX` uses.
- **TanimotoCombo > 1.4 / > 0.8 are Table 1 cutoffs** for comparing alternative entries with each other,
  not a threshold against the ligand you intend to simulate.
- **"These must not be in the binding site"** refers to capped loop ends and glycine linkers, not to
  modelled loops in general.
- **Coordinate error is √3 × Blow DPI** — state which quantity was compared against 0.7 Å. `assess.py`
  does this correctly.
- **Braun places force-field parameter development out of scope**; its water-model references are
  bibliography entries, not recommendations.

One checklist wording to treat with care: item II.3 reads "R − R-free ≤ 0.05". R-free is normally the
larger value, so taken literally almost anything passes. The code implements it as the **gap** between the
two (`assess.GAP_MAX`), which is the intended meaning — but the PDF wording has not been corrected.

Also unverified, so do not present as sourced: the plain-language metric definitions (occupancy, B-factor,
RSCC, R-free, Iridium classes) and the statements about what PDBFixer and Spruce do internally.
