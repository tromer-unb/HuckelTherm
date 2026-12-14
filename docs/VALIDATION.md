# Validation and benchmark provenance

The numerical records under benchmarks/ are a compact export from the LCCMat calculations. Original accepted and rejected entries are retained; personal paths in report metadata are anonymized. The full multi-gigabyte research archive is not stored in Git. The method is numerically validated on six planar carbon prototypes, with quantitative physical transferability outside these prototypes still to establish.

## Reference checks

The full graphene paired validation reused identical displacement geometries: 374 FC3 configurations, max force difference 3.77e-14 eV/Å; FC2 and FC3 relative tensor errors 7.35e-13 and 1.02e-12. At q15, LBTE changed from 2588.01 to 2588.09 W/mK (0.0033%). The installed wheel gave 2588.09 W/mK with valid collision at q15. Archived prior q15 value was 2589.50 W/mK; fresh paired evaluation and archived replay are distinct tests. Installed force checks of graphene, gamma-graphyne and CEY were within 1.37e-11 eV/Å of research code. See pipeline_paired_final.json, installed_force_qa.json and installed_graphene_bte.json.

## Mesh and range

Read six_reference_snapshot.json for all values. Graphene q15/21/31 LBTE 2589.50/3126.27/3733.82; still mesh-dependent. Octagraphene q21/31 LBTE 494.44/525.70. BPN q31 invalid; phagraphene q21 invalid. Gamma-graphyne q11/15/21 LBTE 46.19/47.91/52.56. CEY q15/21 LBTE x/y 9.60/25.64 and 9.75/25.19. CEY FC2 8×8 and FC3 3×3 are required by this tested protocol; n6 FC2 had unstable in-plane modes, n2 FC3 invalid collision despite small local force errors. No universal spatial convergence claim.

## Performance and cost

See gamma_scaling.csv, paired_memory.csv, gpu.csv, mpi_control.csv, mpi_scatter_mpi_16.json, fc3_98.json and fc3_98_shell9.json. Controlled Γ-only CPU scaling uses eight threads on Ryzen 9 5950X, and is a force evaluation, not BTE. Same-node memory comparison uses four threads. Hybrid GPU uses RTX 3060 12 GB and CPU4. MPI 16 configurations/128 atoms: same-node 1/2/4/8/16 ranks 48.06/26.22/16.44/12.22/9.78 s, exact energies and forces; two-node 16 ranks 20.10 s, exact energies and forces. Distributed efficiency includes process and communication overhead.

Ouyang et al. (Chinese Physics Letters 37, 126301, 2020, DOI 10.1088/0256-307X/37/12/126301) reported DFT anharmonic IFCs at 98 atoms taking ~5.5 days/40 cores and MLP ~5 min/10 cores. HuckelTherm eight-core 98-atom FC3: 162 displaced configurations at cutoff 5 Å (62.42 s), 238 at 6.361 Å (149.69 s, ninth distinct radial shell). These are **cross-study** wall-time comparisons, with different machines, cutoffs, algorithms, electronic grids, training requirements and numerical tolerances. Neither a matched accuracy comparison nor a universal speedup claim. No further DFT runs were undertaken for these performance tests.

## Scope and future work

The two frozen parameterizations are not a single universal carbon model. No broad blind validation on the 120/1224 proposed allotropes, hetero-elements, curved/buckled sheets, ionic/polar systems or 4-phonon production prediction is claimed. Fourth-order validation remains research. The article is in preparation; results can be updated only with clear versioning and provenance.

