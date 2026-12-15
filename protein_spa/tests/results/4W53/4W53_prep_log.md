# Preparation log: 4W53, 2026-12-14

- **Atoms:** 1,521 heavy atoms → 3,062 atoms (1,450 heavy; hydrogens added)
- **Protein residues:** 164 → 165 (including caps and built loops)
- **Net charge:** not defined for the input (no hydrogens) → +9 (protein, water and ions +9; MBN 200 (A) +0); +0 after adding ions
- **Inputs and tools:** 4W53 from RCSB (sha256 9c9600b7f705…); assay pH 7.4 (assumed); OpenEye Toolkits 2026.1.0, Spruce 1.9.0.0; PROPKA 3.5.1; ff14SB/TIP3P template check (OpenMM)

## Removed
- EPE 201 (A): crystallisation additive, absent from the assay [I.4, II.12]
- Water 433 (A): overlaps HOH 412 (A) at 1.87 Å [VI.2]
- Water 441 (A): overlaps HOH 357 (A) at 1.43 Å [VI.2]
- 4 crystallographic water(s) deleted by OpenEye Spruce because they clashed with rebuilt side chains [VI.2]

## Added or rebuilt
- MBN 200 (A): bond orders assigned from the RCSB Chemical Component Dictionary; 8 hydrogens added; net charge +0 [IV.1, IV.2]
- Missing side-chain atoms rebuilt by OpenEye Spruce in 8 residue(s) away from the site: Lys 16 (A), Lys 60 (A), Arg 80 (A), Lys 83 (A), Gln 122 (A), Lys 147 (A), Lys 162 (A), Asn 163 (A) [III.1]
- NME cap on the unresolved C-terminal end at Leu 164 (A) (8 residue(s) not modelled), 21.6 Å from the ligand [III.3]
- 11,425 TIP3P waters added in a cube box with 1 nm padding (37,408 atoms in total) [VI.1, VI.5]
- 31 Na+ and 40 Cl− replace waters at least 5 Å from the solute: neutralises +9 and gives 150 mM NaCl (assumed) (neutralise, then add salt) [VI.3, VI.4]
- Parameters assigned with OpenFF Interchange: protein ff14sb_off_impropers_0.0.4.offxml (OpenFF port of Amber ff14SB); ligands, water and ions openff-2.2.1.offxml with TIP3P; ligand charges am1bccelf10 [V.1, V.2, V.4]
- Interchange saved as 4W53_interchange.json and read back with Interchange.model_validate_json: same atoms and the same OpenMM energy [VII.7, VII.8]
- Exported for OpenMM (4W53_openmm_system.xml, 4W53_openmm.pdb); GROMACS (4W53.top, 4W53.gro, 4W53.mdp) [VII.7]

## Changed
- Val 111 (A): conformer A (occupancy 0.80) kept over B (0.20), 3.3 Å from the ligand [III.4]
- Alternate locations resolved in 29 residue(s) away from the site by keeping the highest-occupancy conformer [III.4]
- His 31 (A) is HID (neutral histidine, H on Nδ1): PROPKA pKa 7.3 at pH 7.4; HID kept from the better hydrogen bond, 17.9 Å from the ligand [III.7]
- 2 Asn/Gln/His side chain(s) away from the site flipped 180° by OpenEye Spruce: Asn 53 (A), Gln 69 (A) [III.5]

## Kept on purpose
- Deposited chains A, which match biological assembly 1 [I.2]
- Ligand of interest MBN 200 (A) [I.4]
- 142 crystallographic water(s): crystallographic water [I.4, VI.2]
- Native terminal charges on resolved chain ends of chain(s) A [III.3]
- Nonbonded settings from the force field: Ewald3D-ConductingBoundary electrostatics (PME), 0.9 nm cutoff with a 0.1 nm switch; bonds to hydrogen constrained [VI.7, VII.3, VII.4]

## Needs your review
- MBN 200 (A) protonation and tautomer state (OpenEye reasonable protomer: no change; charge +0) must be checked against the assay pH and by a second person [IV.3, IV.8]
- Val 111 (A), 3.3 Å from the ligand: alternate conformer B is also supported; consider a repeat run from it [III.4, II.10]
- PROPKA ran without the ligand: ionisable residues within 6 Å (Lys 85 (A) (LYS)) may be shifted by the ligand's charge [III.7]
- His 31 (A): PROPKA pKa 7.3 is within 1 of pH 7.4, so its state (neutral HIS) is uncertain, 18.8 Å from the ligand [III.7]
- His 31 (A): OpenEye Spruce's hydrogen-bond optimisation preferred HIP, but PROPKA pKa 7.3 at pH 7.4 gives a different charge state; HID used, 18.8 Å from the ligand [III.7]
- Assay pH not known: protonation states assume pH 7.4; rerun with the assay pH if it differs [I.3]
- Assay salt not given: 150 mM assumed; set it to match the assay [VI.3, I.3]
- Potential energy before minimisation -306,588 kJ/mol; largest force 229,769 kJ/mol/nm on HOH 1638 (3) O: minimise with restraints and equilibrate before production [VII.5, VIII.1]

## Tool messages
- OpenEye Spruce: Warning: For residue LYS 60   A 1   removing clashing solvent molecule HOH 345   A 2
- OpenEye Spruce: Warning: For residue ARG 80   A 1   removing clashing solvent molecule HOH 425   A 2
- OpenEye Spruce: Warning: For residue LYS 83   A 1   removing clashing solvent molecule HOH 440   A 2
- OpenEye Spruce: Warning: For residue LYS 147   A 1   removing clashing solvent molecule HOH 301   A 2
