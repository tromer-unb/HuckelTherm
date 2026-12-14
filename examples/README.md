# Reproducible starting geometries

These three structures are equilibrated research outputs, not new DFT calculations. Use the frozen model classifier and exact numerical meshes below. Use a fresh directory for every run; set BLAS threads to one for multiprocessing.

| Material | Model | k | FC2 | FC3 | h2/h3 Å | cutoff |
|---|---|---|---|---|---|---|
| graphene.extxyz | sp² | 24 24 | 8 8 | 6 6 | .001/.03 | none |
| gamma.extxyz | mixed | 12 12 | 6 6 | 3 3 | .0005/.015 | 5 Å |
| cey.extxyz | mixed | 24 24 | 8 8 | 3 3 | .0005/.015 | 5 Å |

Run from the repository root. Graphene command in README was tested with the installed wheel. Gamma and CEY are proposed RC reproduction commands matching research settings; their complete CLI BTE runs have not yet been independently replayed.

```bash
huckeltherm run examples/structures/gamma.extxyz --no-relax \
  --k 12 12 --fc2 6 6 --fc3 3 3 --h2 .0005 --h3 .015 \
  --fc3-cutoff 5 --q 11 15 21 --workers 4 --out runs/gamma
huckeltherm run examples/structures/cey.extxyz --no-relax \
  --k 24 24 --fc2 8 8 --fc3 3 3 --h2 .0005 --h3 .015 \
  --fc3-cutoff 5 --q 11 15 21 --workers 4 --out runs/cey
```

CEY FC2 has 1280 atoms; the original research required substantial memory/time. Start harmonic-only and monitor resources. The original complete research workflow used tighter joint relaxation and specialized IFC range QA, so do not assume identical results from generic relaxation.

