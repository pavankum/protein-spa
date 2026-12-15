# Saved preparation results

`4W53/` is the output of

```bash
protein-spa prep 4W53 --no-config --engines openmm,gromacs -o protein_spa/tests/results/4W53
```

4W53 is a small protein, so the run is quick. It is kept as a reference for what a run produces:
the change log, the checklist report, the JSON report, the prepared complex (PDB and mmCIF), the
protein alone, the ligand SDF and the GROMACS `.mdp`.

The large files (the Interchange JSON at about 64 MB, the OpenMM system XML, the solvated system,
and the GROMACS `.top` and `.gro`) are not committed. Rerun the command above to regenerate them.
