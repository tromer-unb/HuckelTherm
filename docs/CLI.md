# CLI reference

`huckeltherm --version`, `models`, `classify STRUCTURE`, `force STRUCTURE --k KX KY --backend stream --out DIRECTORY`, `run STRUCTURE [OPTIONS]`. Structures are read with ASE (CIF or extxyz). Planar carbon in xy, vacuum along z, no buckling. The CLI normalizes vacuum to 20 Å.

| Option | Meaning / default |
|---|---|
| --model | auto; explicit carbon2d_sp2_v1 or carbon2d_sp_sp2_v1 must match classification |
| --backend | stream (default), reference, cuda |
| --k KX KY | primitive electronic mesh; 24 24 |
| --fc2 NX NY | harmonic supercell; 8 8 |
| --fc3 NX NY | cubic supercell; 6 6 |
| --q Q [Q ...] | square phonon transport meshes; 21 |
| --temperature T [T ...] | kelvin; 300 |
| --method | rta, lbte or both (default) |
| --workers | CPU displacement processes; 4; CUDA requires 1 |
| --thickness | effective thickness in Å; 3.35 |
| --h2 | harmonic displacement in Å; 0.001 |
| --h3 | cubic displacement in Å; 0.03 |
| --fc3-cutoff | optional Phono3py pair cutoff in Å; unset |
| --max-configs | nonempty cubic displacement budget; 5000 |
| --no-relax | use supplied geometry; equilibrium force gate still applied |
| --harmonic-only | stop after FC2 and harmonic mesh output |
| --out | required; choose fresh directory |

Each component of --k must divide exactly by both supercell sizes. Use --fc3 compatible with --k even in harmonic-only mode.

## Example progression

```bash
huckeltherm classify examples/structures/graphene.extxyz
huckeltherm force examples/structures/graphene.extxyz --out runs/forces
huckeltherm run examples/structures/graphene.extxyz --no-relax \
  --harmonic-only --k 24 24 --fc2 8 8 --fc3 6 6 --q 15 21 31 \
  --workers 4 --out runs/harmonic
huckeltherm run examples/structures/graphene.extxyz --no-relax \
  --k 24 24 --fc2 8 8 --fc3 6 6 --q 15 21 --temperature 200 300 500 \
  --method both --workers 4 --out runs/transport
```

The installed validation run was q15, 300 K, 8 workers, and the bundled relaxed graphene geometry. More meshes and temperatures increase cost and require separate convergence checks. For graphyne and CEY see examples/README.md.

## Output files

- report.json: status, model, parameters, input checksum, meshes, stability and collision diagnostics, κ tensor (xx, yy, zz, yz, xz, xy) and sheet conductance.
- relaxed.extxyz: geometry used, if gates pass.
- fc2_forces.npy, fc3_forces.npy: equilibrium-subtracted force arrays.
- fc2.npy, fc3.npy, phonopy.yaml, phono3py.yaml: IFCs and solver metadata.
- harmonic_qN.npz: q points, signed frequencies, z polarization, DOS and heat capacity.
- rta_qN.npz: frequencies, weights, velocities (Å THz), mode heat capacities (eV/K), gamma (THz), lifetimes (ps), mode conductivity contributions and N/U where available.

Do not interpret `transport complete` as proof of validity: inspect each result's valid_collision flag and skipped meshes; some statuses intentionally terminate without raising an exception. NPZ values are arrays; mode-axis/mesh normalization follows the solver and archived CLI. Do not sum irreducible-mode values without the appropriate weights.

## Troubleshooting

- Missing library: verify environment with python -m pip check. CUDA requires working NVIDIA drivers and cuSOLVER, not merely a GPU.
- Coordination error: confirm elemental carbon, planar coordinates and first-neighbor distances. Do not bypass classifier to force a model.
- Fixed geometry force gate: use the correct model's relaxed geometry or enable relaxation. An input from DFT may not be stationary in EHT.
- Imaginary modes: refine relaxation, electronic sampling, displacement amplitudes and FC2 spatial range. Do not clip.
- Collision invalid: increase FC3 range, refine harmonic and anharmonic convergence, compare RTA; record invalid LBTE values.
- Memory: lower workers, use streaming, reduce pilot mesh, increase supercell only with adequate memory. Never use the same output directory twice.
- File size: YAML and IFCs can be large. Store runs outside Git or in ignored runs/ directories.

