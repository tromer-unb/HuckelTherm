# Physical model and parameterization

HuckelTherm is an explicit electronic-structure model rather than a fitted force field trained on DFT force labels. Its first domain is planar elemental carbon. A generalized eigenproblem H(k) C(k) = S(k) C(k) ε(k) is solved with contracted Slater orbitals. The weighted Wolfsberg–Helmholtz convention is H_ij = F_ij S_ij, F_ij = (ε_i+ε_j)/2 [K + Δ² + (1-K)Δ⁴], Δ=(ε_i−ε_j)/(ε_i+ε_j); on-site diagonal elements are ε_i. Periodic real-space overlaps are Fourier transformed. The contracted double-zeta p radial functions do not increase the basis dimension beyond four orbitals per atom. The overlap matrix must be positive definite.

For Fermi–Dirac occupations p_nk, the electronic free energy sums 2 p_nk ε_nk plus the entropy contribution 2 t [p log p + (1−p) log(1−p)] with uniform k weights; t=0.05 eV and chemical potential fixed by the electron count. The mechanical energy adds A/2 times the sum of squared overlap blocks over directed distinct atomic/image pairs. The mixed-coordination model adds B/2 times the directed sum of max(r0−r,0)^4. The factor 1/2 avoids double-counting. The overlap force uses -Σ f C†(∂H−ε∂S)C, plus derivatives of repulsion. Tabulated overlap derivatives are evaluated by central differences of the overlap blocks (10⁻⁴ Å); do not confuse this with IFC displacement amplitudes.

## Electronic fitting and calibration

The thermal sp² p-DZ family uses existing PBE/SIESTA reference bands (DZP, 300 Ry real-space mesh cutoff, 20 Å vacuum, fixed geometries). Graphene, octagraphene and biphenylene form the electronic training family. Candidate basis sets and optimizers were compared, including differential evolution, CMA-ES, Nelder–Mead and Powell. The archived p-DZ family uses CMA-ES with Nelder–Mead polishing, 600 objective evaluations, seed 20261014, selected-band RMSE, gap MAE and parameter regularization (weights 1, 0.35, 0.04); the exact archived objective settings are necessary for reproducing the fit. The fit was not chosen solely by band RMSE: mechanical stability and transferability matter. Phagraphene was excluded from the initial family training but was inspected in development, so it is not a pristine final blind test.

The overlap repulsion A is calibrated using structural stationarity. With x and y the strain derivatives of the unit overlap energy and electronic energy, respectively, minimization of ||y+A x||² gives A=−(x·y)/(x·x). The short-range model uses the existing sp5 electronic parametrization and A=22.1 eV, with B calibrated to a symmetric graphyne structural displacement at r0=1.35 Å. No force labels from DFT and no κ fitting are used. The full fitting workflow is separate from this application package: [BandFit](https://github.com/tromer-unb/yaehmop-bandfit) and [PyYAeHMOP](https://github.com/tromer-unb/PyYAeHMOP). The archived frozen JSON values, not rounded entries below, define the production parameters.

| Quantity | sp² p-DZ | mixed sp/sp² |
|---|---:|---:|
| E_s (eV) | −14.947970 | −13.190199 |
| E_p (eV) | −12.219036 | −9.431812 |
| K | 2.794483 | 3.224016 |
| ζ_s (bohr⁻¹) | 2.731925 | 2.634063 |
| ζ_p1 (bohr⁻¹) | 2.272368 | 2.038489 |
| ζ_p2 (bohr⁻¹) | 0.853153 | — |
| p radial coefficient ratio | 0.122073 | — |
| A (eV) | 24.694267 | 22.100000 |
| B (eV/Å⁴) | — | 1389.076711 |
| r0 (Å) | — | 1.35 |

Automatic selection uses neighbors inside 1.85 Å: all degree three -> sp²; exclusively degree two/three with at least one degree two -> mixed. Other coordination is rejected. The planar xy input must contain only carbon. SHA256 verification rejects changed model JSONs; do not edit in place. For research on other elements or models, create a new version, regenerate compatible overlap tables, implement the required basis and repulsion, and validate energies, forces, stability and transport before use. There is no generic custom-parameter CLI in RC1.

## Vibrations and BTE

FC2 = ∂²E/∂u∂u and FC3 = ∂³E/∂u∂u∂u are reconstructed from symmetry-reduced displaced forces with equilibrium-force subtraction. Phonopy obtains mass-weighted dynamical matrices, signed frequencies and eigenvectors; Phono3py reconstructs cubic tensors and solves the three-phonon BTE. RTA uses κ_ab = Σ_λ C_λ v_λa v_λb τ_λ / V; direct LBTE accounts for off-diagonal mode coupling. Normal and Umklapp contributions are reported in RTA where exposed by the solver. Mode lifetimes use τ=1/(4πγ) with gamma in THz and τ in ps. The sheet is normalized using thickness 3.35 Å (κ multiplied by vacuum/thickness); sheet conductance κ·thickness in W/K is also reported. Transport neglects isotopes, boundaries, defects, electronic thermal transport, fourth-order scattering and phonon renormalization.

The code never clips imaginary frequencies. Nonpositive frequencies away from Γ block transport; near-Γ checks sample five radii and 24 directions. Near-Γ min below −0.001 THz blocks transport; below −0.0001 THz warns. LBTE collision eigenvalues below −10⁻⁸ are rejected. Small residual numerical anomalies and spatial and mesh convergence remain material-dependent. Rejected results are not valid predictions. The RC uses the equilibrium force gate 10⁻⁴ eV/Å for supplied fixed geometry; relaxation gate 10⁻⁵ eV/Å and 0.005 N/m. Research workflows may use stricter tests.

## Execution model

Reference and streaming backends share the physical model. Streaming assembles H/S per k and only keeps needed density-matrix blocks. Dense diagonalization remains cubic in orbital count. CPU worker processes distribute displacements; CUDA uses native double-precision cuSOLVER for the generalized eigenproblem only. Standalone MPI benchmarks distribute independent displacements, not individual matrix eigensolves. No new BTE solver is implemented.

