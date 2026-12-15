# Checklist report: 4W53

Status is PASS (inspected and supported), REVIEW (needs judgement), ACTION (needs correction), UNKNOWN (no evidence) or N/A. A tool finishing without errors is never counted as PASS.

| ID | Item | Status | Finding |
|---|---|---|---|
| I.1 | Protein construct and sequence | REVIEW | Modelled chains: A (164 residues modelled, 1–164). Compare boundaries, mutations and tags with the assay construct. |
| I.2 | Biological assembly | REVIEW | Assembly and chains as listed in the change log; confirm they form the functional unit used in the experiment. |
| I.3 | Assay conditions | UNKNOWN | Assay pH not known; 7.4 assumed for protonation. Give the assay pH, salt and temperature. |
| I.4 | Bound components | PASS | 144 non-polymer groups classified with a stated reason (see change log). |
| I.5 | Membrane environment | N/A | No membrane indicators (lipids, 'membrane' in the title) found. |
| II.1 | Experimental basis | PASS | X-Ray Diffraction structure. |
| II.2 | Resolution | PASS | 1.56 Å (< 3.5 Å). |
| II.3 | R-free and R − R-free gap | PASS | R-free 0.205, R 0.174, gap 0.031. |
| II.4 | Coordinate error | UNKNOWN | No DPI or ESU recorded in the file. |
| II.5 | Iridium classification | UNKNOWN | Iridium class not computed by this tool. |
| II.6 | Ligand density (RSCC) | PASS | RSCC MBN 200 (A) 0.96 (> 0.90). |
| II.7 | Occupancy | REVIEW | site residues below 0.80: Val 111 (A). |
| II.8 | B-factors | PASS | Mean B: ligand 17.6, site 13.6, protein 16.4 Å² (general practice†). |
| II.9 | Completeness near the ligand | REVIEW | missing side-chain atoms in Lys 83 (A), Gln 122 (A). |
| II.10 | Alternate conformations | REVIEW | site residues with alternates: Val 111 (A). |
| II.11 | Crystal contacts | PASS | No crystal-packing atoms within 6 Å of the ligand. |
| II.12 | Waters and additives | PASS | No additives within 6 Å of the ligand; 0 water(s) within 3.5 Å (density support not checked). |
| II.13 | Covalent binding | PASS | No covalent link between the ligand and the protein. |
| II.14 | Ligand similarity | UNKNOWN | No --target-smiles given, so similarity to the simulated ligand was not checked. |
| II.15 | Crystallisation conditions | PASS | Recorded: data collected at 100 K; crystallised from: 20% (w/v) PEGF-4000, 10% 2-propanol, 0.1 M HEPES, 50 mM 2-mercaptoethanol, 50 mM 2-hydroxyethyl disulfide. Alternatives not compared. |
| II.16 | Selection rationale | REVIEW | This tool prepared the given entry only: record why it was chosen over alternatives. |
| III.1 | Missing side chains and atoms | PASS | 8 residue(s) completed by OpenEye Spruce; none near the ligand. |
| III.2 | Missing loops | PASS | 0 loop(s) built (PDBFixer, no template); 1 gap(s) or unresolved end(s) capped. |
| III.3 | Chain breaks and termini | PASS | True termini identified from the deposited sequence and kept charged; 1 cap(s) placed on unresolved ends. |
| III.4 | Alternate locations | REVIEW | Alternate locations resolved by highest occupancy (see change log). |
| III.5 | HIS/ASN/GLN orientations | REVIEW | Asn/Gln/His orientations optimised by OpenEye Spruce; 2 flipped (0 near the ligand). Judge site residues against the ligand contacts. |
| III.6 | Disulfide bonds | PASS | 0 disulfide bond(s) detected from SG–SG distances and kept. |
| III.7 | Protonation and tautomeric states | REVIEW | States from PROPKA 3.5.1 at pH 7.4 (ligand not included); non-standard states: none. See the change log for uncertain residues. |
| III.8 | Catalytic residues and metals | UNKNOWN | No metals kept; catalytic residues are not identified automatically. |
| III.9 | Hydrogen placement | PASS | Hydrogens placed by OpenEye Spruce to match the assigned states. |
| III.10 | Automated tools: manual inspection | REVIEW | This is an automated tool: inspect the prepared site manually before use ([1] §5.1.1, p. 16). |
| IV.1 | Ligand chemical identity | PASS | Bond orders and connectivity of MBN 200 (A) matched to the RCSB Chemical Component Dictionary. |
| IV.2 | Ligand stereochemistry | PASS | 3D stereochemistry matches the reference definition (double-bond geometry and atropisomers not checked†). |
| IV.3 | Ligand protonation and tautomers | REVIEW | Proposed state only (MBN 200 (A): OpenEye reasonable protomer: no change, charge +0). Bound and unbound states at the assay pH were not enumerated. |
| IV.4 | Binding pose and alignment | PASS | Experimental ligand pose kept unchanged. |
| IV.5 | Ligand rotamers and ring flips | REVIEW | Ligand rotamers and ring orientations were not re-examined. |
| IV.6 | Protein–ligand contacts | PASS | 0 close contact(s) within 6 Å of the ligand; hydrogen bonds and salt bridges still need visual inspection. |
| IV.7 | Waters overlapping the ligand | PASS | No kept water overlaps the ligand (all ≥ 2.2 Å). |
| IV.8 | Independent review | REVIEW | Charge and tautomer states must be checked by a second experienced person. |
| V.1 | Protein force field | PASS | Every protein, cap, water and ion residue matched an ff14SB/TIP3P template in OpenMM; protein net charge +9. |
| V.2 | Ligand parameters | PASS | Ligand parameters are generated at system set-up; SDF files with bond orders and hydrogens are provided for MBN 200 (A). Ligands parameterised with openff-2.2.1.offxml; partial charges am1bccelf10. |
| V.3 | Nonstandard components | REVIEW | Need parameters outside ff14SB: MBN. |
| V.4 | Force-field compatibility | PASS | Force-field combination is chosen at system set-up; the template check used ff14SB with TIP3P. OpenFF-recommended combination: ff14sb_off_impropers_0.0.4.offxml for the protein and openff-2.2.1.offxml (with TIP3P and its ions) for everything else. |
| V.5 | Complex assembly | PASS | Components assembled; chain and residue identifiers kept; no duplicate atoms. |
| V.6 | Parameter and topology audit | PASS | ff14SB system built in OpenMM for protein, caps, water and ions; 3047 atoms checked. Interchange built; total charge -0.000 e; energy -306,588 kJ/mol (OpenMM); JSON round trip identical. |
| VI.1 | Water model | PASS | TIP3P, as parameterised in Sage and recommended with ff14SB. |
| VI.2 | Crystallographic waters and ions | PASS | All 142 crystallographic waters and 0 ion(s) kept for solvation. |
| VI.3 | Neutralisation and salt | REVIEW | Neutralised; Na+/Cl− at 150 mM (assumed); method: neutralize. |
| VI.4 | Ion placement | PASS | Ions placed at least 5 Å from the solute. |
| VI.5 | Solvation box | PASS | cube box with 1 nm padding. |
| VI.6 | Membrane systems | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VI.7 | Periodicity and long-range electrostatics | PASS | Periodic box with PME electrostatics; 0.9 nm cutoff is below half the box. |
| VII.1 | Ensemble and conditions | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VII.2 | Thermostat and barostat | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VII.3 | Constraints and timestep | PASS | Bonds to hydrogen constrained by the force field; test the timestep by energy conservation before production. |
| VII.4 | Nonbonded settings | PASS | PME, 0.9 nm cutoff, 0.1 nm switch, as defined by Sage and the ff14SB port. |
| VII.5 | Minimisation | REVIEW | Not minimised: minimise with restraints before equilibration. |
| VII.6 | Equilibration protocol | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VII.7 | Input-file and topology checks | PASS | Exported for OpenMM, GROMACS; Interchange JSON written and read back. |
| VII.8 | Reproducibility record | PASS | JSON report records the input checksum, options, software versions and every decision. |
| VIII.1 | Minimisation behaviour | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VIII.2 | Early energy and temperature | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VIII.3 | Protein structural integrity | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VIII.4 | Ligand pose and contacts | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VIII.5 | Metals and cofactors | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |
| VIII.6 | Solvent and box behaviour | N/A | Not done by this tool: belongs to system set-up or MD, after preparation. |

Totals: PASS 34, REVIEW 16, ACTION 0, UNKNOWN 5, N/A 11
