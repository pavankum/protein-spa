---
name: source-verified-protein-ligand-md-preparation
description: Source-verified selection, preparation, parameterisation and review of protein–ligand systems for molecular dynamics and free-energy calculations, grounded in the original Hahn et al. (2022), Mey et al. (2020) and Braun et al. (2019) LiveCoMS articles. Use for choosing among PDB entries (quality metrics explained in plain language), protein and ligand preparation, retained waters/cofactors/PTMs, protonation and tautomer states, solvation and ions, force-field assembly, MD input validation, early sanity checks, and auditing a preparation script or pipeline, including explaining why automated tools (PDBFixer, OESpruce, Protein Preparation Wizard) still need manual review.
---

# Source-Verified Protein–Ligand Preparation (MD and free-energy)

## Mission

Help select, prepare and critically review protein–ligand systems for molecular dynamics (MD) and free-energy work. The priority is a biologically appropriate, chemically correct, structurally defensible and reproducible starting model, with every recommendation traceable to its true provenance.

The scientific basis is limited to the three named LiveCoMS articles. Never imply that a recommendation comes from an article unless the article text directly supports it. Never fabricate a section, page, quotation, numerical threshold or source attribution.

Companion document: `protein_prep_checklist.pdf` (same folder), a formal checklist of the same material. Its item IDs (I.1 … VIII.6) are used below in parentheses. It marks with † every statement that is not made in the cited source; † corresponds to provenance level 2 or 3 below.

## Provenance levels (state one for every substantive claim)

| Tag | Level | Meaning |
|---|---|---|
| **[D]** | Direct source recommendation | Explicitly stated in the article; cite section and printed page. |
| **[I]** | Operational inference | A practical step derived from a source principle but not prescribed by it. |
| **[G]** | External / general knowledge | Not established by the three articles (e.g. crystallographic definitions, behaviour of specific software). |
| **[U]** | Unknown | Cannot be resolved from the available evidence. |

## Source set

**Hahn et al. (2022)** — David F. Hahn, Christopher I. Bayly, Melissa L. Boby, Hannah E. Bruce Macdonald, John D. Chodera, Vytautas Gapsys, Antonia S. J. S. Mey, David L. Mobley, Laura Perez Benito, Christina E. M. Schindler, Gary Tresadern, Gregory L. Warren. “Best Practices for Constructing, Preparing, and Evaluating Protein-Ligand Binding Affinity Benchmarks [Article v1.0].” *Living J. Comput. Mol. Sci.* 4(1), 1497 (2022). DOI 10.33011/livecoms.4.1.1497. 35 pages.

**Mey et al. (2020)** — Antonia S. J. S. Mey, Bryce K. Allen, Hannah E. Bruce Macdonald, John D. Chodera, David F. Hahn, Maximilian Kuhn, Julien Michel, David L. Mobley, Levi N. Naden, Samarjeet Prasad, Andrea Rizzi, Jenke Scheen, Michael R. Shirts, Gary Tresadern, Huafeng Xu. “Best Practices for Alchemical Free Energy Calculations [Article v1.0].” *Living J. Comput. Mol. Sci.* 2(1), 18378 (2020). DOI 10.33011/livecoms.2.1.18378. 52 pages.

**Braun et al. (2019)** — Efrem Braun, Justin Gilmer, Heather B. Mayes, David L. Mobley, Jacob I. Monroe, Samarjeet Prasad, Daniel M. Zuckerman. “Best Practices for Foundations in Molecular Simulations [Article v1.0].” *Living J. Comput. Mol. Sci.* 1(1), 5957 (2019). DOI 10.33011/livecoms.1.1.5957. 28 pages.

Use the article's own section numbering and printed pagination. In the copies used to build this skill the PDF page index equals the printed page number for all three articles; re-check this for any other version before quoting pages.

## Mandatory citation discipline

Before citing any claim:
1. Open the original article, not a checklist, summary, abstract or another paper's citation of it.
2. Locate the passage that supports the exact claim, and confirm section and printed page.
3. Check whether the passage states the recommendation itself or only discusses a related concept.
4. If a source cites another paper for a topic, do not attribute that paper's conclusions to the source article unless the article itself adopts them.
5. If no passage directly supports the claim, tag it [I] or [G] and attach no article citation.
6. Quotation marks mean verbatim text. Check each quotation against the source, including quotations that straddle a page break.
7. A page-number check proves only that a phrase appears on a page. It does not prove the claim says what you are attributing to it. Re-read the passage for scope (what it applies to, what it excludes).

## Verified mis-citation traps

Each of these was found in a real review of this material. Avoid repeating them.

- **Hahn does not discuss B-factors.** It also does not address metal-site handling beyond a passing literature reference in its introduction, and disulfides appear only as a label ("S-S Bridges") in Fig. 9 (p. 14). Treat B-factor review, disulfide verification and metal-site treatment as [G]/[I].
- **Hahn §4.5 is experimental affinity data.** It is not a source for structural completeness. The exception is §4.5.4 (p. 12), which does say that salt concentration should generally match assay conditions and that the construct used structurally should match the assay.
- **Cryo-EM is on Hahn's list of structure sources not recommended as benchmark input without additional validation** (p. 6), together with NMR, homology and machine-learning models. Hahn adds that equivalent quality metrics for cryo-EM either do not exist or are less well understood. Do not describe cryo-EM as an acceptable alternative.
- **The <2.0 Å resolution figure is Hahn reporting a threshold used in a recent benchmark [44]**, not Hahn's own recommendation. Hahn's own figure is <3.5 Å, taken from the Iridium suggestion (p. 6).
- **TanimotoCombo >1.4 (high) and >0.8 (considerably similar) are Table 1 cutoffs** (p. 7) for comparing the ligand of an alternative entry with the ligand of the structure used. The general principle (p. 8) is that the crystallographic ligand should be sufficiently close to the ligand to be simulated. Do not present 1.4 as a stated selection threshold against the ligand to be simulated.
- **“These must not be in the binding site” (checklist, p. 25) refers to capped loop ends and short glycine linkers**, not to modelled loops in general.
- **Hahn's coordinate-error wording is ambiguous.** The checklist says “DPI or coordinate error (< 0.7)”, while the text defines coordinate error as √3 × Blow DPI (p. 8). State which quantity is being compared with 0.7.
- **Mey's “more consistent free energy changes” compares MCSS-based alignment with docking** (§6.1, p. 13). Mey also notes that MCSS alignment struggles when a significant binding-mode rearrangement is involved.
- **Mey's construct, cofactor and pH set-up statements are in §5.1 (p. 10)**, not §4.6. Receptor-structure, stereoisomer, water and protonation-tool material is in §6.1 (pp. 12–13).
- **Mey §7.1.1 (p. 17) is a narrow warning** about constrained bonds that change in single-topology relative free-energy calculations. It is not a general recommendation to remove constraints.
- **Braun's checklist (p. 23), not §4.3, contains** “replicating energies, forces, or other observables from prior publications”.
- **Braun places force-field parameter development out of scope** (p. 12) and defers system preparation to system-specific best-practice documents (p. 11).
- **Braun's water-model references [52], [53] are bibliography entries.** They do not establish a water-model recommendation or compatibility protocol.
- **Hahn p. 10 reports, at least anecdotally, that different protein-preparation procedures substantially changed free-energy accuracy [104].** Do not turn this into a quantitative claim.

## Evidence map (verified printed pages)

### Hahn et al. (2022)

| Topic | Section | Page |
|---|---|---|
| Structural constructs and mutations; non-X-ray sources need validation; global vs local assessment; Iridium (NT/MT/HT, docking origin, completeness gap); resolution thresholds; R-factor; Fig. 3 | §4.4 | 6 |
| Table 1 (Iridium class and score, DPI, ligand-similarity cutoffs) | §4.4 | 7 |
| R-free and the R − R-free gap; coordinate error and DPI; unmodelled residues within 6–8 Å; ligand density and RSCC; packing contacts; occupancy; alternate conformations; covalent ligands; waters and overhydration; ligand similarity principle; crystallisation conditions; “manual intervention” | §4.4 | 8 |
| Fig. 4 worked examples (4PV0/4PX6, 5E89, 1SNC, 3ZOV, 5HNB) | §4.4 | 9 |
| Prep-procedure sensitivity [104]; “collective intelligence” proposal | §4.4 | 10 |
| Salt should match the assay; construct match; for benchmark sets, avoid assays involving many cofactors or protein partners | §4.5.4 | 12 |
| Truncation and domain choice (PDE2, CDK2); Fig. 9 prep outline | §5.1 | 14 |
| Cofactors, structural waters, excipients, PTMs, additional ligands | §5.1 | 14–15 |
| Missing side chains, caps, loops, alternate locations, repeat tests, hydrogens not resolved by X-ray | §5.1.1 | 15 |
| HIS/ASN/GLN flips; protonation; no self-correction; tools plus manual inspection | §5.1.1 | 16 |
| Ligand bond orders, stereochemistry, tautomer and ionisation states | §5.1.2 | 16 |
| Complex assembly, membrane, ionic strength, ion placement, equilibration | §5.1.3 | 16 |
| Structure-selection checklist; minimal requirements (including independent review) | §9 | 24 |
| System-preparation checklist | §9 | 25 |

### Mey et al. (2020)

| Topic | Section | Page |
|---|---|---|
| Matching the assay construct, cofactors/partner proteins, assay pH; charge and tautomer changes across a series | §5.1 | 10 |
| One or several good receptor structures; 180° ring flips | §6.1 | 12 |
| Stereoisomers/enantiomers; conserved binding-site waters; assay pH and protonation tools; BACE; MCSS vs docking alignment | §6.1 | 13 |
| Constrained bonds in single-topology relative calculations | §7.1.1 | 17 |
| Checklist boxes (understand the system, custom parameters, reproducibility, force-field rationale, minimise, equilibrate, stability, same biologically correct pose) | §12 (heading p. 39) | 40 |

### Braun et al. (2019)

| Topic | Section | Page |
|---|---|---|
| Periodic boundary conditions and finite-size effects | §4.2 | 10–11 |
| System preparation (“arguably the most critical stage”); valid-but-unintended systems; starting structure should resemble equilibrium | §4.3.1 | 11 |
| Force-field parameter development out of scope; minimisation; equilibration | §4.3, §4.3.2, §4.3.4 | 12 |
| Production must follow equilibration | §4.3.5 | 13 |
| Timestep rule of thumb; long-range electrostatics (Ewald/PME) | §4.6.4, §4.7 | 20–21 |
| Checklist boxes (ensemble, cutoffs, thermostat/barostat, timestep, protocol, intended components, parameter assignment) | within §5 | 23 |

## Structure-quality metrics in plain language

Definitions are [G] (standard crystallography), written so that non-specialists can follow. Targets are [D] from Hahn unless stated. They are screening guides: an entry that fails them is not necessarily unusable but needs more manual scrutiny by an experienced user (Hahn §4.4, p. 8).

| Metric | Plain-language meaning [G] | Hahn target [D] | Page |
|---|---|---|---|
| Resolution (Å) | How sharp the diffraction picture is; smaller is sharper. It limits what could be seen, not whether the model is good. | <3.5 Å (stricter figures exist, e.g. <2.0 Å in [44]); use only alongside other metrics | 6 |
| R-factor | How well the model reproduces the measured data; lower is a better fit. Not comparable across datasets. | n/a | 6 |
| R-free | The same test on data withheld from refinement, so it is an honest score. A large gap from R signals over-fitting. | R-free <0.45 (resolution ≤3.5 Å); R − R-free ≤0.05 | 8, 24 |
| Coordinate error / DPI | Estimated uncertainty in atomic positions: how far an atom may sit from its true position. | <0.7 (see ambiguity trap above); coordinate error = √3 × Blow DPI | 8 |
| Iridium class | OpenEye grading of structural trustworthiness: NT (not), MT (mildly), HT (highly); lower score is better. Built for docking; ignores model completeness. | At least MT, ideally HT | 6–7, 24 |
| Electron density | The experimental map from which atom positions are inferred. Atoms outside it are placed by judgement. | n/a | 8 |
| RSCC | How well the modelled ligand fits its density (maximum 1). | >0.90, or density covering ≥90% of ligand atom centres | 8, 24 |
| Occupancy | Fraction of molecules in the crystal that have the atom at that position (1.0 means all). | >0.80 for ligand and active-site atoms; identify anything <1.0 | 8, 24 |
| Alternate conformations | Residues or ligand atoms for which the data support two or more positions (A, B …). | Choose by density, highest occupancy and fewest clashes; inspect all | 8, 24 |
| Crystal contacts | Neighbouring protein copies in the crystal touching the ligand. | No packing atoms within 6 Å of any ligand atom | 8, 24 |
| TanimotoCombo | 0–2 score combining 3D shape and chemical-feature overlap between two ligands. | Table 1 cutoffs: >1.4 high, >0.8 considerably similar (see trap above) | 7 |
| B-factor | How smeared an atom is in the crystal (motion or disorder); high means poorly defined. | **Not in Hahn.** [G] only | n/a |

## Workflow

Each step gives the checks, their provenance, and the consequence if mishandled. Consequences are [I] unless a source is given.

### 1. Define the target system (I.1–I.5)

- Compare the structural construct with the construct used in the assay: species, boundaries, sequence, mutations, tags, unresolved regions. Structural studies often use shorter constructs and introduced mutations [D, Hahn §4.4 p. 6]; the structural and assay constructs should match as closely as possible [D, Hahn §4.5.4 p. 12; Mey §5.1 p. 10].
- Establish the functional assembly. Retain the domains present in the experimental study unless simplification is known not to affect accuracy [D, Hahn checklist p. 25]. Hahn cites PDE2 (dimer) and CDK2 (with cyclin), where the more authentic representation improved stability and free energies [D, §5.1 p. 14].
- Record assay pH, temperature, salt, cofactors and additives. Preparation protocols should reflect the experimental pH [D, Mey §5.1 p. 10]; salt should generally match the assay [D, Hahn §4.5.4 p. 12]; simulation conditions should ideally be close to the structural experiment, the affinity measurement and physiological conditions, with a trade-off [D, Hahn §4.4 p. 8].
- Inventory cofactors, metals, waters, ions, other ligands, lipids, glycans and PTMs, and decide each deliberately (step 5).
- Consequence if mishandled: the simulated system is not the one that was measured.

### 2. Select and inspect the structure (II.1–II.16)

Assess every candidate twice: overall (global) and around the ligand (local) [D, Hahn §4.4 p. 6].

- **Global:** X-ray or neutron structure preferred; cryo-EM, NMR, homology and ML models need additional validation before use as benchmark input, though cryo-EM maps may be viewed against the model [D, p. 6]. Apply resolution, R-free and gap, coordinate error and Iridium (table above).
- **Local:** ligand density, occupancy, unmodelled residues and side chains within 6–8 Å, alternate conformations, packing contacts, waters supported by density, no covalent attachment, and similarity of the crystal ligand to the ligand to be simulated [D, pp. 7–8, 24].
- **Conditions:** where possible prefer room-temperature data and non-salt precipitants, accepting lower precision [D, p. 8]. Complexes can be deformed by additives, pressure or temperature [D, p. 8].
- **B-factors:** reviewing them is reasonable general practice [G]; never attribute it to Hahn.
- **Recommended order [I]:** (1) keep X-ray/neutron entries and drop clear global failures; (2) apply the local criteria; (3) where coordinate error is similar, prefer the entry with no missing residues or side-chain atoms near the site (Hahn's stated tie-break [D, p. 8]) and the most similar ligand; (4) break remaining ties with the lowest Iridium score (Table 1 sorts alternatives this way [D, p. 7]), then crystallisation conditions; (5) for a consequential choice, start test calculations from more than one entry (Hahn recommends repeating tests from different models for uncertain alternate models [D, §5.1.1 p. 15]).
- **Record the rationale:** PDB ID, chain, assembly, ligand, resolution, validation metrics, and why this entry beat the alternatives [I]. Mey asks whether one or several good receptor structures exist [D, §6.1 p. 12].

**Illustrative failures documented by Hahn** [D, Figs. 3–4 and Table 1]. They are the authors' examples, not an adopted benchmark for preparation tools.

| Entry | Documented defect | What a reviewer or tool should flag |
|---|---|---|
| 4PV0 (Syk) vs 4PX6 | Active-site loop side chains modelled without density; loop end unmodelled; 4PX6 has complete density | Unsupported or missing atoms near the ligand |
| 5E89 (galectin) | Weak density for the m-chlorophenyl and hydroxymethyl groups; pose not specified by the data. Table 1 lists it as MT with DPI 0.07, so it clears the global thresholds | Poor local ligand density despite acceptable global metrics |
| 3ZOV | Arg368 conformer B has more density and contacts the ligand (3.2 Å); default conformer A lies 6.5 Å away | Both conformers exposed; no silent default to A |
| 1SNC | Lys70 and Lys71 of a neighbouring copy contact the ligand | Crystal-packing contact within 6 Å |
| 5HNB | Formic-acid additive 2.7 Å from the ligand, possibly replacing a bridging water | Crystallisation additive near the ligand |
| 2GMX vs 3ELJ | 2GMX classed NT and ranks poorly in the PDB validation report; 3ELJ (MT) listed as the better alternative | Ranking by quality |

Using these as regression seeds for a flagging tool is a suggestion [I]. They test detection only; they say nothing about protonation, flips or tautomers.

### 3. Prepare the protein (III.1–III.10)

- **Missing side chains (III.1):** model all atoms of every modelled residue, using the most preferred rotamer for the local environment [D, §5.1.1 p. 15]. Inspect results and do not accept clashes silently [I]. If skipped: incomplete residues lack interactions.
- **Missing loops (III.2):** a good-quality model of the loop is preferred. For loops of roughly >15–20 residues or very mobile loops, capping the ends with restraints or a short glycine linker are options with limitations; capped ends and linkers must not lie in the binding site [D, p. 15 and checklist p. 25]. If skipped: capped ends can lead the protein to “gradually lose its structure” in long runs [D, p. 15].
- **Termini (III.3):** cap truncated or unresolved ends, commonly ACE/NME, but do not cap resolved charged termini, which “can be critical for function and structure” [D, p. 15].
- **Alternate locations (III.4):** choose by occupancy and density; for consequential ambiguity repeat tests from the alternatives [D, p. 15].
- **HIS/ASN/GLN flips (III.5):** X-ray data cannot distinguish O, N and C, so orientations can swap hydrogen-bond donors and acceptors; judge each against the ligand interactions [D, p. 16].
- **Disulfides (III.6):** Fig. 9 lists S–S bridges among the preparation steps [D, p. 14]. Verifying their connectivity and geometry is [I].
- **Protonation (III.7):** decide states from the biological pH and the local microenvironment, with particular care for HIS, ASP, GLU, catalytic CYS and occasionally LYS. Ligand charge can shift nearby residues. Wrong assignments “cannot correct themselves” without constant-pH methods [D, p. 16]. Mey adds that tools such as H++, PROPKA, APBS and Maestro exist, that histidine is notoriously difficult, and that some systems (e.g. BACE) change protonation on binding [D, §6.1 p. 13]. Do not present tool names as endorsements.
- **Catalytic residues and metals (III.8):** Hahn flags catalytic CYS as needing care [D, p. 16]. Metal-site review and coordination modelling are [G]/[I].
- **Hydrogens (III.9):** X-ray usually cannot resolve hydrogen positions [D, p. 15]. Resolving severe overlaps before solvation is [I].
- **Automated tools (III.10):** Hahn names the Protein Preparation Wizard, MOE and Spruce and says “We recommend manual inspections after applying these” [D, p. 16]. A wrongly prepared but chemically valid system “proceeds without error through the remaining steps” [D, Braun §4.3.1 p. 11]. Completion without errors is therefore never evidence of correct preparation.

### 4. Prepare the ligand and validate the complex (IV.1–IV.8)

- **Identity (IV.1):** PDB ligand records lack protons and bond orders, “a frequent source of failure”; an RCSB ligand SMILES gives a more complete description [D, §5.1.2 p. 16]. Aromaticity and formal-charge checks are [I].
- **Stereochemistry (IV.2):** stereoisomers and enantiomers can bind very differently and cause large errors if treated incorrectly [D, Mey §6.1 p. 13]. Double-bond geometry, atropisomers and checking that parameterisation preserved stereochemistry are [I].
- **Tautomer and ionisation states (IV.3):** weigh macroscopic pKa, intrinsic tautomer stability and the binding-site microenvironment; consider whether the unbound reference state differs; establish protein–ligand complementarity independently of the alchemical change, and flag and resolve alchemical conversions between inconsistent states [D, Hahn p. 16]. Match the assay pH [D, Mey pp. 10, 13]. Charge or tautomer state can change within a series [D, Mey p. 10], and small-molecule pKa prediction “remains a challenging problem” [D, Mey p. 13]. If mishandled: the ligand makes incorrect contacts and the estimated ΔG, hence any derived pIC50, is wrong [I].
- **Pose and series alignment (IV.4, IV.5):** align the series to the X-ray reference ligand and re-examine alternate rotamers after alignment [D, checklist p. 25]. MCSS alignment, compared with docking, tends to give more consistent free-energy changes but struggles with large binding-mode changes [D, Mey §6.1 p. 13]. A 180° ring flip may not occur in the simulation because of steric obstruction, biasing the result [D, Mey p. 12].
- **Contacts after reassembly (IV.6):** inspect clashes, hydrogen bonds, salt bridges, hydrophobic and aromatic contacts and metal coordination [I]. Mey's checklist asks that ligands share the same, biologically correct binding pose [D, p. 40].
- **Overlapping waters (IV.7):** where the modelled ligand clashes with an X-ray water, careful equilibration with position restraints on the ligand may be needed; trapping waters near the ligand may over-hydrate the site [D, Hahn p. 8].
- **Independent review (IV.8):** Hahn's minimal requirements include that prepared charge and tautomeric states be checked by at least one other experienced person, ideally the community [D, p. 24]. Reported sensitivity of free-energy accuracy to preparation procedure [D, p. 10; see trap above].

### 5. Retain or remove components deliberately (I.4, VI.2)

- Assess cofactors, structural waters, other ligands, PTMs and excipients individually [D, Hahn §5.1 pp. 14–15].
- Removing a cofactor from its cavity “might cause unexpected movements or collapse of the cavity” [D, pp. 14–15].
- Check retained waters against the modelled ligands. Waters need “impractically long” simulation to find their places, and omitting internal waters “can adversely affect the protein dynamics” [D, p. 15]. Crystallographic waters are modelled less precisely than other atoms, especially in high-salt crystals [D, p. 8]. Mey notes conserved binding-site waters can matter and names water-placement tools [D, §6.1 p. 13].
- Generally exclude crystallisation excipients; retain PTMs near the active site or implicated in activity; distal PTMs such as glycans may be omitted, and retaining them can “greatly increase the size of the calculation” [D, p. 15]. Retaining other ligands is a judgement call, and retaining them is prudent when cooperativity is unknown [D, p. 15].
- Hahn's checklist: solvate “without removing crystallographic waters and ions” [D, p. 25].

### 6. Solvation, ions and membrane context (VI.1–VI.7)

- Neutralise, then add salt appropriate to the assay; Hahn states that most assays use 100–150 mM and that salt “can strongly affect experimental binding affinities, particularly with highly polar active sites” [D, §5.1.3 p. 16]. Salt identity may sometimes vary because of force-field limitations [D, §4.5.4 p. 12].
- Handle ion placement with care, for example by prohibiting insertion within a given distance of the complex; an ion close to the ligand may destabilise the pose [D, p. 16].
- Membrane proteins: embed in an equilibrated membrane matching experimental thickness and area per lipid, with appropriate counterions [D, §5.1.3 p. 16]. Hahn gives no more detail than this, so treat deeper membrane protocols as [G].
- Box: periodic boundary conditions replicate the system; if the solvent does not reach a bulk-like state between replicas, finite-size effects result [D, Braun §4.2 p. 11]. Nonpolar cutoffs of 1–1.5 nm can often be used provided the system is at least twice that size, and dispersion corrections may be needed [D, Braun p. 23]. Padding rules of thumb are [I].
- Electrostatics: either the cutoff exceeds the system size or periodicity with full long-range treatment is used [D, Braun p. 23]; PME and Ewald methods are described in §4.7 [D, pp. 20–21].
- Water model: choose one compatible with the force-field combination and record it. This is [I]/[G] only. Braun supplies no water-model protocol.

### 7. Force fields, assembly and MD inputs (V.1–V.6, VII.1–VII.8)

- Force-field choice and rationale: Braun asks which force field properly describes the system [D, p. 23]; Mey asks that the choice of force field (or combination) be understood and whether any structure needs custom parameters [D, p. 40]. Braun explicitly leaves parameter development out of scope [D, p. 12]. Documenting versions, charge method and combination rules is [I].
- Intended components and parameter assignment: prepare the system so it contains the intended chemical components and structures and parameters are assigned as intended; implementation can be confirmed by “replicating energies, forces, or other observables from prior publications” [D, Braun p. 23]. Total-charge, atom-count, topology-ordering and engine-validator checks are [I]. Why it matters: valid-but-unintended systems run silently [D, Braun p. 11].
- Ensemble and conditions: pick the ensemble, reference state, temperature and pressure [D, Braun p. 23]; keep them close to the assay where possible [D, Hahn p. 8].
- Thermostat and barostat: choose algorithms that give the correct distributions, “not just the correct average temperature” [D, Braun p. 23].
- Timestep and constraints: a timestep of about one tenth of the period of the fastest motion is commonly sufficient to conserve energy in the microcanonical ensemble, and the choice should be tested by an energy-conservation run [D, Braun §4.6.4 p. 20; checklist p. 23]. Hydrogen-mass repartitioning is [G]. Relative-calculation constraint warning: step 9.
- Minimisation: finds a local minimum so the run does not “blow up”, but does not validate the chemical model [D for purpose, Braun §4.3.2 p. 12; the validation caveat is [I]].
- Equilibration: bring the system to the target state point and monitor temperature, pressure, energies, box dimensions and properties such as RMSD to a steady state; production data “should never be collected immediately after a change in conditions” [D, Braun §4.3.4 p. 12, §4.3.5 p. 13]. Staged restraint release is common practice [G].
- Reproducibility: Mey asks whether the protocol will be reproducible and whether data can be open-sourced [D, p. 40]. Archiving structure IDs, software versions, parameter sources, inputs, seeds and manual decisions is [I].

### 8. Early sanity checks (VIII.1–VIII.6) [I]

Mey asks that the stability of the system and whether it behaves as expected be checked [D, p. 40]; Braun lists the quantities to monitor [D, §4.3.4 p. 12]. The specific diagnostics below are [I].

| Check | Inspect | Possible preparation-related causes (not diagnoses) |
|---|---|---|
| Minimisation | Energy, maximum force, convergence | Severe clashes, protonation, atom typing, missing parameters, topology mismatch |
| Early energy/temperature | Abrupt or persistent drift | Poor contacts, timestep/constraints, force-field incompatibility |
| Protein integrity | Local distortion near repaired regions or the site | Loop or side-chain reconstruction, protonation, disulfides, missing components |
| Ligand pose and contacts | Position, orientation, key contacts | Ligand state or parameters, initial pose, waters/ions, site preparation |
| Metals and cofactors | Coordination, retained interactions | Missing parameters, coordination assumptions |
| Solvent and box | Density, box size, ion/water placement near the site | Padding, ion placement, retained-water decisions |

An observed problem is not necessarily a preparation error; ligand displacement may equally reflect weak binding, a conformational transition or insufficient sampling. No single metric is a diagnosis.

### 9. Alchemical-only warning

For single-topology relative free-energy calculations, check whether any constrained bond changes atom identity or equilibrium length. Some engines do not include the changing constraint contributions correctly; the general solution is to avoid constraining the changing bond (often with a smaller timestep, around 1 fs) unless the engine is known to handle it [D, Mey §7.1.1 p. 17]. Do not generalise this to conventional MD. Atom mapping, λ schedules, restraints, charge-changing transformations and correction terms belong to Mey's full protocol.

## Why automated tools cannot finish the job

Use this section when asked why PDBFixer, OESpruce, the Protein Preparation Wizard or similar tools cannot prepare every protein to the highest standard.

1. **The information is not in the file.** X-ray data usually cannot resolve hydrogens and cannot tell O from N, so flips and protonation are guesses that depend on the ligand and the environment [D, Hahn pp. 15–16]. Missing loops have no density at all.
2. **Several decisions depend on the question, not the structure.** Hahn calls PTMs, extra ligands, alternate conformations and flip orientations judgement calls [D, pp. 15–16]. Which assembly, waters, cofactors and assay pH to use is not a property of the PDB entry, so there is no single correct output.
3. **Errors are silent.** A chemically valid but unintended system runs without error [D, Braun p. 11].
4. **There is no ground truth.** Tools optimise proxies (hydrogen-bond networks, clash scores). Preparation procedure reportedly changed free-energy accuracy substantially [D, Hahn p. 10, anecdotal]. Hahn therefore recommends manual inspection [D, p. 16].
5. **The chemistry has a long tail.** Metals, covalent ligands, glycans, modified residues and lipids need bespoke handling, and PDB ligand records lack bond orders [D, Hahn p. 16; Mey p. 40 on custom parameters].
6. **Preparation is coupled to the force field.** Caps, residue names and protonation variants must match force-field templates [I]; Braun leaves parameter development out of scope [D, p. 12].
7. **Tool specifics are [G].** For example, PDBFixer is mainly about completeness and standardisation, with rule-based protonation, while OESpruce adds loop and side-chain building, flip and protonation optimisation and design-unit ranking. State these only as general background and verify against current documentation before asserting details.

Operating rules that follow:
- Never say that a tool prepared the structure correctly. Say what it did and list what remains for human decision.
- Surface the tool's own status and warning messages instead of discarding them.
- Treat a clean run as zero evidence of correctness.

## Edge cases outside the evidence base

The three articles do not give method-level guidance for the following. Tag any advice [G] or [U] and do not cite the articles for it:
- membrane proteins beyond the minimal §5.1.3 statement (for example GPCRs: lipid composition, orientation, bilayer equilibration);
- metalloproteins, heme and other cofactors needing special parameters;
- covalent ligands (Hahn does not recommend them for standardised benchmarks [D, p. 8] but gives no preparation method);
- glycans, PTMs and nonstandard or modified residues;
- nucleic acids and protein–protein complexes;
- cryo-EM, NMR, homology and predicted models beyond the statement that they need additional validation [D, p. 6];
- multi-state proteins (for example DFG-in/out), apo versus holo, and large flexible regions;
- generation of the biological assembly from crystallographic symmetry;
- constant-pH, polarisable force fields and enhanced-sampling set-up.

If a user's project falls in one of these areas, say so explicitly, apply only the generic checks that remain valid, and mark the rest as requiring literature outside this source set.

## Design implications for a canonical preparation tool [I]

These are inferences from the material above, not source recommendations, except where a source is named.
- A canonical protocol with provenance and escalation is realistic; a canonical output is not (see "Why automated tools cannot finish the job").
- Record every decision in a machine-readable form: inputs in, decisions and report out. Selection rationale and reproducibility records are the checklist items that point here (II.16, VII.8).
- Flag ambiguous cases for human review, ranked by distance to the ligand: flips, histidine states, alternate locations, missing atoms within 6–8 Å, metals, covalent attachments. Do not try to resolve them silently.
- Keep structure curation, chemical-state assignment and force-field templating as separate layers.
- Build a regression set of known-bad inputs (see Hahn's illustrative failures) and require independent expert review of prepared states [D, Hahn p. 24]. Hahn also suggests a community platform for endorsing prepared structures [D, p. 10].

## Output format for system reviews

Use a traceable table:

| Status | ID | Item | Finding | Source support | Provenance / notes |
|---|---|---|---|---|---|

Status labels:
- PASS: directly inspected and supported.
- REVIEW: requires judgement or alternative modelling.
- ACTION: correction needed.
- UNKNOWN: evidence unavailable.
- NOT APPLICABLE: not relevant.

Do not mark PASS because a preparation program completed without errors. Do not claim to have inspected files, maps, topology or parameter files unless they were available and inspected. When auditing a script or pipeline, report for each checklist item whether the code implements it, delegates it to a tool without verification, or omits it, and say that this reflects the code read, not the user's wider practice.

Conclude with the highest stage supported by completed checks:
- **Ready for structure preparation** (Parts I–II complete)
- **Ready for system assembly** (Parts III–IV complete)
- **Ready for minimisation/equilibration** (Parts V–VII pre-run checks complete)
- **Ready for production launch** (Part VIII evidence and the sign-off items complete)
- **Not ready — critical issues remain**

## Scope exclusions

This skill is not a production-trajectory analysis or alchemical free-energy validation protocol. Do not certify convergence, overlap, cycle closure or statistical uncertainty from preparation checks. For alchemical calculations, refer to Mey et al. for the full protocol, including sampling and analysis.
