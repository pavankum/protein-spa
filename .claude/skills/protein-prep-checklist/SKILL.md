---
name: protein-prep-checklist
description: Prepare or review protein-ligand systems for molecular dynamics and free-energy calculations against an eight-part checklist (system definition, PDB structure selection, protein and ligand preparation, force fields, solvation and ions, MD inputs, early sanity checks). Use this whenever the user wants to choose a PDB entry, clean up or "prep" a protein or complex, assign protonation or tautomer states, handle missing loops, waters, cofactors or ligands, check output from Spruce, PDBFixer, MOE or the Protein Preparation Wizard, audit a preparation script, or ask whether a system is ready to simulate, even if they don't mention a checklist.
---

# Protein–ligand preparation checklist

A wrongly prepared system that is still chemically valid "proceeds without error through the remaining steps" ([3] p. 11). So the job is to inspect each decision and record it. A tool finishing cleanly is not evidence that the system is right.

## How to work through it

Match the depth to the request:

- **Preparing a system:** go through Parts I–VIII in order, because later choices depend on earlier ones (assay pH drives protonation, the assembly drives the box).
- **Reviewing a prepared structure or tool output:** Parts III–IV, plus Part II for the source entry.
- **Auditing a script or pipeline:** for each item, say whether the code implements it, delegates it to a tool without checking, or omits it.
- **A single question:** go to the relevant Part and answer with the item ID and source.

While doing so:

- Mark PASS only for something you actually inspected (file, map, validation report, topology).
- If the construct, assay pH, salt or cofactors are unknown, ask. If you have to proceed, state the assumption and mark the item UNKNOWN.
- Do not silently settle judgement calls (flips, histidine states, alternate locations, missing atoms, metals). Show the options and the evidence, starting with those nearest the ligand.
- Surface the warnings and status messages from preparation tools.
- Keep a change log as you go, in the format of the Change log section below. Preparation is not finished until the user has it.

## Sources and the † mark

- [1] Hahn et al. 2022, benchmark construction, doi:10.33011/livecoms.4.1.1497
- [2] Mey et al. 2020, alchemical free-energy calculations, doi:10.33011/livecoms.2.1.18378
- [3] Braun et al. 2019, foundations of molecular simulation, doi:10.33011/livecoms.1.1.5957

**†** marks a recommendation or consequence that the cited source does not state: it is inference or general practice. Keep the † when you pass such a point on, and never present it as a published recommendation.

Numerical thresholds come from [1] unless noted. They are screening guides: an entry that fails one needs more scrutiny by an experienced user, not automatic rejection ([1] p. 8).

This skill is distilled from `protein_prep_checklist.pdf` at the repository root. Page numbers are the articles' printed pages as given there. Check the article itself before quoting it in a publication.

## Part I: Define the biological system

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| I.1 | Record species, construct boundaries, sequence, mutations, tags, unresolved regions and PTMs; compare with the assay construct. | You model something other than what was measured†. Structural constructs are often truncated or mutated. | [1] §4.4 p. 6; [2] p. 40 |
| I.2 | Establish monomer, oligomer or complex. Keep the domains and chains present in the experiment unless simplification is known not to affect accuracy. | For PDE2 (dimer) and CDK2 (with cyclin), the authentic assembly gave more stable simulations and better free energies. | [1] §5.1 p. 14, p. 25 |
| I.3 | Record assay pH, temperature, salt type and concentration, cofactors and additives. | Wrong protonation and conditions†. Salt "can strongly affect experimental binding affinities, particularly with highly polar active sites". | [1] §5.1.3 p. 16; [2] §6.1 p. 13 |
| I.4 | Inventory cofactors, metals, waters, ions, other ligands, lipids, glycans and modifications. Decide each one individually; exclude crystallisation additives. | Removing a cofactor "might cause unexpected movements or collapse of the cavity". Distal glycans can "greatly increase the size of the calculation". | [1] §5.1 pp. 14–15 |
| I.5 | Membrane proteins: define composition and orientation, and build a membrane instead of using bulk water. Match experimental thickness and area per lipid, with suitable counter-ions. | The environment is not the protein's physical setting†. | [1] §5.1.3 p. 16 |

## Part II: Select the structure

Procedure (a synthesis of the criteria in [1]):

1. Keep X-ray or neutron entries and drop clear failures on the global criteria (II.1–II.5).
2. Apply the binding-site criteria (II.6–II.14). Good global quality does not make up for a poorly defined site.
3. Where coordinate error is similar, prefer no missing residues or side-chain atoms near the site ([1] p. 8) and the most similar ligand.
4. Still tied: lowest Iridium score, then the more representative crystallisation conditions.
5. Record the choice. If it is consequential, start test calculations from more than one entry ([1] p. 15 advises this for uncertain alternate models).

| ID | Criterion (target) | Notes and risk | Source |
|---|---|---|---|
| II.1 | X-ray or neutron structure. For cryo-EM, inspect the model against the map. | Cryo-EM, NMR, homology and ML models need additional validation before use as benchmark input. | [1] §4.4 p. 6 |
| II.2 | Resolution < 3.5 Å (stricter: < 2.0 Å). | Screening only; resolution alone can favour a poorly built model†. | [1] p. 6 |
| II.3 | R-free < 0.45 (resolution ≤ 3.5 Å); gap between R and R-free ≤ 0.05. | A larger gap indicates over-fitting. | [1] pp. 6, 8, 24 |
| II.4 | Coordinate error < 0.7 Å. | [1]'s checklist says "DPI or coordinate error (< 0.7)", but its text defines coordinate error = √3 × Blow DPI. State which quantity you compared. | [1] p. 8 |
| II.5 | Iridium class MT or better (HT preferred); lower score is better. | Built for docking; ignores completeness. Example: Jnk1 2GMX is NT, 3ELJ (MT) is the better choice. | [1] pp. 6–7, 24 |
| II.6 | Ligand RSCC > 0.90 (density covering ≥ 90% of ligand atom centres). | 5E89: weak ligand density, pose not specified by the data. | [1] pp. 8–9, 24 |
| II.7 | Occupancy > 0.80 for ligand and binding-site atoms; identify partial atoms. | A partial pose is treated as the only one†. | [1] pp. 8, 24 |
| II.8 | Review B-factors of ligand and site residues†. | High values mean less reliable positions†. Not discussed in [1]. | general practice† |
| II.9 | No missing residues or side-chain atoms within 6–8 Å of the ligand. | 4PV0: loop side chains modelled without density; 4PX6 is complete. | [1] pp. 8–9, 24 |
| II.10 | Inspect every alternate conformer; choose by density and occupancy. | 3ZOV: Arg368 B has more density and contacts the ligand (3.2 Å); default A is 6.5 Å away. | [1] pp. 8–9, 24 |
| II.11 | No crystal-packing atoms within 6 Å of any ligand atom. | 1SNC: Lys70 and Lys71 of a neighbouring copy contact the ligand. | [1] pp. 8–9, 24 |
| II.12 | Site waters supported by density; crystallisation additives removed. | 5HNB: formic acid 2.7 Å from the ligand may replace a bridging water. Excess waters may over-hydrate the site. | [1] pp. 8–9, 15, 24 |
| II.13 | Ligand neither covalently bound nor likely to have reacted. | It would be treated as freely associating†. Not recommended for standardised benchmarks. | [1] pp. 8, 24 |
| II.14 | Crystal ligand close to the one to be simulated. Table 1 of [1] treats TanimotoCombo > 1.4 as high and > 0.8 as considerable similarity. | The binding mode may not transfer, giving a wrong start pose†. | [1] pp. 7–8 |
| II.15 | Prefer room-temperature data and non-salt precipitants. | Additives, pressure or temperature can deform the complex. Secondary, since room-temperature data are less precise†. | [1] p. 8 |
| II.16 | Record entry, chain, assembly, ligand, resolution, metrics and why it beat the alternatives. Repeat tests from another entry if consequential†. | An undocumented choice cannot be audited†. | [1] p. 15; [2] p. 12 |

## Part III: Prepare the protein

Split protein and ligand, prepare them separately, then reassemble ([1] Fig. 9).

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| III.1 | Rebuild missing side chains and atoms (most favoured rotamer). Inspect; do not accept clashes or bad geometry silently†. | Incomplete residues lack their interactions†. | [1] §5.1.1 p. 15 |
| III.2 | Model missing loops where a reliable model exists. For loops over ~15–20 residues or very mobile ones, cap with restraints or use a short glycine linker. Caps and linkers must not be in the binding site. | Capped loop ends can make the protein "gradually lose its structure" in long runs; large modelled loops add instability. | [1] pp. 15, 25 |
| III.3 | Separate true termini from chain breaks. Cap unresolved ends (ACE/NME); keep native chemistry on resolved termini. | Capping a true terminus removes a charge that "can be critical for function and structure"; an uncapped break adds a spurious charge†. | [1] p. 15 |
| III.4 | Choose alternate locations by occupancy and density. Near the site, repeat tests from the alternatives. | A wrong conformer changes the contacts. | [1] p. 15 |
| III.5 | Check HIS/ASN/GLN orientations against hydrogen-bond and ligand-contact networks; compare both when ambiguous. | X-ray data cannot distinguish O from N (or C from N), so donors and acceptors can be swapped, possibly for the whole run. | [1] p. 16 |
| III.6 | Identify disulfides; verify connectivity and geometry†. | Wrong topology and local structure†. | [1] Fig. 9 p. 14 |
| III.7 | Assign protonation and tautomers at assay pH (HIS, ASP, GLU, catalytic CYS, LYS), using local environment and ligand charge. Treat ionisable residues near the site, and histidine tautomers†, one by one. | Wrong states "cannot correct themselves" without constant-pH methods, which affects ΔG†. | [1] p. 16; [2] p. 13 |
| III.8 | Manually review catalytic residues, metal sites, buried ionisable groups and unusual states; model metal coordination consistently†. | Generic protonation or parameters may not suit specialised sites†. | [1] p. 16 (catalytic CYS); metals† |
| III.9 | Add hydrogens to match the protonation model; check networks and remove severe overlaps before solvation†. | X-ray data usually do not resolve hydrogens; overlaps cause large initial forces†. | [1] p. 15; [3] p. 12 |
| III.10 | Manually inspect the output of automated tools (Protein Preparation Wizard, MOE, Spruce). | Faults are not signalled. | [1] p. 16; [3] p. 11 |

## Part IV: Prepare the ligand and validate the complex

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| IV.1 | Verify connectivity, bond orders and stereochemistry (and aromaticity and formal charge†) against a trusted source, such as the RCSB SMILES. | PDB ligand records lack protons and bond orders, "a frequent source of failure". | [1] §5.1.2 p. 16 |
| IV.2 | Confirm all stereocentres. Also check double-bond geometry, atropisomers, and that parameterisation preserved them†. | Stereoisomers can bind very differently. | [1] p. 16; [2] p. 13 |
| IV.3 | Enumerate plausible protonation and tautomer states at assay pH, bound and unbound. Document uncertainty and test alternatives. Establish complementarity independently of the alchemical change and resolve inconsistent conversions. | Wrong contacts, so wrong ΔG and derived pIC50†. | [1] p. 16; [2] p. 13 |
| IV.4 | Use the experimental pose; align related ligands to it. MCSS alignment tends to give "more consistent free energy changes" than docking. | ΔΔG may reflect pose rather than chemistry†. | [1] p. 25; [2] p. 13 |
| IV.5 | Re-examine ligand rotamers and ring orientations after alignment. | A blocked 180° ring flip may never happen in the run, biasing the result. | [1] p. 25; [2] p. 12 |
| IV.6 | After reassembly, inspect clashes, hydrogen bonds, salt bridges, hydrophobic and aromatic contacts and metal coordination†. Ligands should share the same, biologically correct pose. | A present pose can still be chemically inconsistent†. | [2] p. 40 |
| IV.7 | Keep site waters at first. Where a modelled ligand overlaps one, resolve it by a documented restrained relaxation. | Restrained equilibration may be needed for stability; trapped waters may over-hydrate the site. | [1] p. 8 |
| IV.8 | Have charge and tautomer states checked by at least one other experienced person. | At least anecdotally, preparation procedure substantially affected free-energy accuracy. | [1] pp. 10, 24 |

## Part V: Force fields and assembly

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| V.1 | Choose and document the protein force field and version; confirm templates, terminal patches, protonation variants and special residues are supported†. | Failure or silent mis-assignment†. | [3] p. 23; [2] p. 40 |
| V.2 | Parameterise the ligand compatibly with protein force field and water model; check atom types, bonded terms, charges and coverage†. | Wrong energetics or instability†. | [1] Fig. 9; [2] p. 40 |
| V.3 | Identify components needing custom parameters (cofactors, metals, covalent links, modified residues, glycans, lipids); validate their provenance†. | The run may work while the chemistry is wrong†. | [2] p. 40 |
| V.4 | Check compatibility across all components; record versions, charge method, water model and combination rules†. | An unjustified combination invalidates the model†. | [2] p. 40; [3] p. 23 |
| V.5 | Confirm chain IDs, atom names, residue numbering, connectivity and no duplicate atoms†. | Lost or duplicated components go unnoticed†. | [1] p. 25 |
| V.6 | Audit total charge, atom count, connectivity, exclusions, constraints, templates and atom ordering†; run engine validation†. Where possible confirm by "replicating energies, forces, or other observables from prior publications". | Topology errors are hard to diagnose after a long run†. | [3] pp. 11, 23 |

## Part VI: Solvation, ions and box

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| VI.1 | Choose a water model compatible with the force fields; document it. | Changes the physical model†. | general practice†; [2] p. 40 |
| VI.2 | Solvate without removing crystallographic waters and ions; confirm they fit the prepared protein and ligand. | Waters need "impractically long" runs to find their places; omitting internal ones "can adversely affect the protein dynamics". | [1] pp. 15, 25 |
| VI.3 | Neutralise, then add salt to match the assay (NaCl, typically 100–150 mM; not universal). | Salt can strongly affect affinities. | [1] §5.1.3 p. 16 |
| VI.4 | Forbid ion insertion within a set distance of the complex; inspect ions near the ligand, site and charged groups†. | A nearby ion may destabilise the pose. | [1] p. 16 |
| VI.5 | Choose box shape and padding to keep periodic images apart, allowing for cutoffs and motion†. | Finite-size effects if solvent is not bulk-like between images. | [3] §4.2 pp. 10–11, 23 |
| VI.6 | Membranes: check orientation, composition, dimensions, water access, ions and clashes†. | Environment is not the intended system†. | [1] p. 16 |
| VI.7 | Set periodic boundaries with full long-range electrostatics (commonly PME), consistent with cutoff and box. | Truncated electrostatics unless the cutoff exceeds the system size. | [3] pp. 10–11, 20–21, 23 |

## Part VII: MD inputs

| ID | Check | Risk if wrong | Source |
|---|---|---|---|
| VII.1 | Specify ensemble, temperature and pressure; follow experiment where appropriate and document deviations. | A different thermodynamic state from the assay†. | [3] p. 23; [2] p. 40; [1] p. 8 |
| VII.2 | Choose thermostat and barostat giving "the correct distribution of temperatures, not just the correct average temperature". | Incorrect sampled distributions†. | [3] p. 23 |
| VII.3 | Set constraints and timestep to suit the force field and any hydrogen-mass repartitioning†; test by energy conservation in NVE. For relative free energies, do not constrain bonds that change unless the engine handles it correctly. | Energy drift; wrong results for changing bonds. | [3] pp. 20, 23; [2] §7.1.1 p. 17 |
| VII.4 | Document electrostatics, cutoffs, neighbour list, Lennard-Jones, dispersion correction and switching, consistent with the force field†. Nonpolar cutoffs of 1–1.5 nm often suffice if the system is at least twice that size. | Artefacts†. | [3] p. 23, §4.7 |
| VII.5 | Minimise by a documented protocol; confirm no severe clashes or large forces; restrain as needed†. | Minimisation does not validate the chemistry†. | [3] p. 12; [2] p. 40 |
| VII.6 | Equilibrate in stages with restraint release†; monitor temperature, pressure, energy, box and RMSD to steady state. | Production data "should never be collected immediately after a change in conditions". | [3] pp. 12–13 |
| VII.7 | Run engine preprocessing; confirm counts, charge, molecules, constraints, box, cutoffs, outputs and atom ordering. | Inconsistencies surface only in expensive runs†. | general practice†; [3] p. 23 |
| VII.8 | Archive structure IDs, software and force-field versions, parameter sources, inputs, seeds and manual decisions†. | The protocol cannot be reproduced or audited†. | [2] p. 40 |

## Part VIII: Early sanity checks

[2] (p. 40) asks that stability and expected behaviour be checked, and [3] (p. 12) describes what to monitor. The possible causes below are all general practice†.

| ID | Inspect | Possible preparation causes† |
|---|---|---|
| VIII.1 | Minimisation: energy, maximum force, convergence, distortion | Clashes, protonation, atom typing, missing parameters, topology–coordinate mismatch |
| VIII.2 | Early energy and temperature: abrupt or persistent anomalies | Poor contacts, constraints or timestep, force-field incompatibility |
| VIII.3 | Protein integrity, especially repaired regions and the site | Loop or side-chain rebuild, protonation, disulfides, missing components |
| VIII.4 | Ligand position, orientation and key contacts | Ligand state or parameters, start pose, waters or ions, site preparation |
| VIII.5 | Metal and cofactor coordination | Parameters, coordination assumptions, omitted components |
| VIII.6 | Density, box size, water and ion placement near the site | Padding, ion placement, solvation, retained waters |

A problem here is not proof of a preparation error: a ligand can also leave because of weak binding, a conformational transition or poor sampling.

## Change log

Every preparation ends with a change log that says exactly what was done to the user's structure, so they can follow it without opening a file. It is also the record of decisions that II.16 and VII.8 ask for. Write each entry when you make the change; a log reconstructed afterwards misses things. Save it as `<name>_prep_log.md` next to the prepared files, and show it in your reply.

- **One bullet, one change, one line:** what changed, where (residue, number, chain), why, and the checklist ID.
- **List every chemically meaningful change separately:** removals, protonation states, flips, alternate-location choices, caps, renamed residues, ligand states, and anything near the ligand. Roll routine bulk steps into one bullet with a count.
- **Record what was done, not what was intended.** A skipped or failed step gets its own bullet.
- **Keep the before/after totals** (atoms, residues, net charge) so the log can be checked against V.6.
- **Quote tool warnings exactly** under "Tool messages", instead of paraphrasing them.
- **Use plain words.** Explain residue codes the first time, as in "HIE (Nε-protonated histidine)".
- **List open questions nearest the ligand first,** with the option used and the alternative.

Use these headings, in this order, and drop any that would be empty. In the example below every value is invented, to show the format:

```markdown
# Preparation log: <entry> chain A, <date>

- **Atoms:** 2,390 → 4,731 (hydrogens added)
- **Protein residues:** 301 → 303 (two caps added)
- **Net charge:** +1 → +1
- **Inputs and tools:** <entry> from RCSB; assay pH 7.4; <tool and version>; <force field and version>

## Removed
- Glycerol GOL 501 (A): crystallisation additive, absent from the assay [I.4, II.12]
- Alternate location B of Arg 212 (A): lower occupancy and weaker density than A [III.4]

## Added or rebuilt
- Side chain of Lys 74 (A) rebuilt beyond CB, most favoured rotamer, no clashes [III.1]
- Chain break between Gly 120 and Ala 135 (A) capped with ACE/NME, 18 Å from the ligand [III.2, III.3]
- Hydrogens added to all 303 residues at pH 7.4 [III.9]

## Changed
- His 64 (A) set to HIE (Nε-protonated histidine): its Nε hydrogen-bonds the ligand carbonyl [III.7]
- Asn 140 (A) amide flipped 180°: removes an O–O clash, adds a hydrogen bond to Ser 32 [III.5]
- Ligand amine protonated (charge +1) at pH 7.4 [IV.3]

## Kept on purpose
- All 58 crystallographic waters and the Zn²⁺ ion [I.4, VI.2]
- Disulfide Cys 22–Cys 87 (A), geometry checked [III.6]

## Needs your review
- His 201 (A), 3.8 Å from the ligand: HIE used; HID equally plausible, worth a test run [III.7]

## Tool messages
- <tool>: "<each warning or error, exactly as printed>"
```

## Reporting

Use one row per item that applies:

| ID | Status | Finding | Action needed | Source |
|---|---|---|---|---|

Status is PASS, REVIEW (needs judgement), ACTION (needs correction), UNKNOWN (no evidence) or N/A.

Before calling a system ready for production, confirm each of these is reviewed and recorded:

- [ ] Construct, assembly, assay conditions, retained components (Part I)
- [ ] Structure quality, binding-site support, selection rationale (Part II)
- [ ] Missing atoms and loops, termini, flips, protonation, disulfides (Part III)
- [ ] Ligand identity, stereochemistry, bond orders, states, pose; states independently reviewed (Part IV)
- [ ] Compatible, validated parameters for every component (Part V)
- [ ] Assembly, box, ions, periodicity, nonbonded settings (Part VI)
- [ ] Ensemble, coupling, constraints, timestep, minimisation, equilibration; inputs archived (Part VII)
- [ ] Input validation and early sanity checks done; open issues documented (Part VIII)

## Out of scope

Production-trajectory analysis and free-energy convergence are not covered. Alchemical calculations also need the set-up and analysis checks in [2]: atom mapping, λ schedules, restraints, charge-changing transformations and correction terms.

## Finding the evidence in a PDB file

These are practical pointers for the legacy PDB format, not part of the checklist.

| Need | Where to look |
|---|---|
| Resolution; R, R-free, coordinate error | `REMARK 2`; `REMARK 3` |
| Missing residues; missing atoms | `REMARK 465`; `REMARK 470` |
| Data-collection temperature; crystallisation conditions | `REMARK 200`; `REMARK 280` |
| Biological assembly | `REMARK 350` |
| Disulfides; covalent and metal links | `SSBOND`; `LINK` |
| Alternate location, occupancy, B-factor | `ATOM`/`HETATM` columns 17, 55–60, 61–66 |

RSCC comes from the wwPDB validation report, not the coordinate file. Crystal contacts require generating symmetry mates first. An empty or absent record does not prove there is nothing to report, especially in edited or converted files.
