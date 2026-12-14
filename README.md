<p align="center"><img src="docs/assets/huckeltherm-logo.svg" alt="HuckelTherm — from electronic structure to thermal transport" width="900"></p>

<p align="center">
  <a href="docs/User_Guide.pdf"><b>User guide (PDF)</b></a> ·
  <a href="docs/INSTALL.md">Installation</a> ·
  <a href="docs/THEORY.md">Theory</a> ·
  <a href="docs/VALIDATION.md">Benchmarks</a> ·
  <a href="examples/">Examples</a> ·
  <a href="https://github.com/tromer-unb/HuckelTherm/issues">Issues</a>
</p>

<p align="center">
<img alt="Release candidate 1.0.0rc1" src="https://img.shields.io/badge/version-1.0.0rc1-008C91">
<img alt="Python 3.10+" src="https://img.shields.io/badge/Python-%E2%89%A53.10-356E9C">
<img alt="License MIT" src="https://img.shields.io/badge/license-MIT-64748B">
<img alt="Scope planar carbon" src="https://img.shields.io/badge/scope-planar%20carbon-F0A94D">
</p>

# HuckelTherm

**A semiempirical electronic-structure framework for harmonic and anharmonic phonons and lattice thermal conductivity.**

HuckelTherm constructs a differentiable extended Hückel energy surface, calculates forces, extracts second- and third-order interatomic force constants (IFCs), and delegates phonon transport to established Phonopy and Phono3py solvers. Its first release candidate targets planar elemental carbon using two frozen coordination-dependent models. Electronic band and structural references inform parameterization; no DFT forces or thermal-conductivity targets are used for training. New materials can be evaluated without running DFT during application.

> Research release candidate, not a general-purpose validated potential. The manuscript is in preparation. GPU diagonalization and standalone MPI displacement benchmarks are validated in the documented scope; complete distributed BTE integration and fourth-order IFCs are not production features.

## Quick start

Clone the repository to obtain the examples and the prebuilt, previously tested wheel:

```bash
git clone https://github.com/tromer-unb/HuckelTherm.git
cd HuckelTherm
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install dist/huckeltherm-1.0.0rc1-py3-none-any.whl
huckeltherm --version
huckeltherm models
huckeltherm classify examples/structures/graphene.extxyz
```

The wheel can also be installed directly from this repository:

```bash
python -m pip install "https://raw.githubusercontent.com/tromer-unb/HuckelTherm/main/dist/huckeltherm-1.0.0rc1-py3-none-any.whl"
```

**Conda / Mamba:** create an isolated environment and install the same wheel with pip. No separate conda-forge package or PyPI release is claimed.

```bash
conda env create -f environment.yml
conda activate huckeltherm
python -m pip install dist/huckeltherm-1.0.0rc1-py3-none-any.whl
```

Source installation for developers: `python -m pip install .` (standard packaging configuration, not yet independently tested in a clean environment). See [installation notes](docs/INSTALL.md) for dependency versions, offline installation and platform caveats.

## First thermal calculation

The example geometry is already relaxed in the frozen model. Use a fresh output directory. Set BLAS thread limits when using multiple workers.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
huckeltherm run examples/structures/graphene.extxyz \
    --no-relax --k 24 24 --fc2 8 8 --fc3 6 6 \
    --q 15 --temperature 300 --method both \
    --workers 8 --out runs/graphene_q15
```

For a new CIF, omit `--no-relax`; orient the sheet in the xy plane. The model must pass coordination, equilibrium, phonon and collision diagnostics. An exit code alone is not a scientific validity criterion: inspect `report.json`.

## Method in brief

| Stage | Operation |
|---|---|
| Electronic structure | Nonorthogonal contracted Slater basis; weighted Wolfsberg–Helmholtz Hamiltonian; generalized Hermitian eigenproblem |
| Mechanical energy | Electronic free energy plus overlap-norm repulsion; short-range quartic correction for mixed coordination |
| Forces | Analytic electronic response including overlap derivative; finite differences of tabulated overlap blocks |
| Phonons | Symmetry-reduced displacements; FC2 and FC3; unmodified signed frequencies; stability diagnostics |
| Transport | Phono3py three-phonon RTA and direct LBTE; finite mesh, thickness convention 3.35 Å; no isotopic scattering |
| Performance | Per-k streaming, CPU processes, experimental FP64 CUDA eigensolver; standalone MPI tasks |

Frozen parameters, hashes, equations and fitting strategy are in [Theory and parameterization](docs/THEORY.md). The `k` mesh is an electronic primitive-cell mesh and must divide exactly by each supercell dimension; the `q` mesh is a phonon transport mesh. These numerical controls are not fitted parameters.

## Numerical evidence

Selected three-phonon results at 300 K; W m⁻¹ K⁻¹, thickness 3.35 Å. Both axes are shown; values are finite-mesh estimates, not fully converged predictions.

| Material | RTA x / y (q21) | LBTE x / y | LBTE q |
|---|---:|---:|---:|
| Graphene | 617.52 / 617.52 | 3126.27 / 3126.27 | 21 |
| Octagraphene | 246.86 / 246.86 | 494.44 / 494.44 | 21 |
| Biphenylene | 265.68 / 199.66 | 521.95 / 337.02 | 21 |
| Phagraphene | 172.16 / 143.76 | 371.30 / 227.96 | 15 |
| γ-graphyne | 32.99 / 32.99 | 52.56 / 52.56 | 21 |
| CEY | 5.14 / 15.73 | 9.75 / 25.19 | 21 |

Higher-mesh LBTE solutions may remain mesh-sensitive or fail collision positivity. BPN q31 and phagraphene q21 are not accepted. These benchmarks used material-specific research protocols, not a claim that every workflow is automatically reproduced by the RC CLI.

## Computational performance

<img src="docs/assets/performance.svg" width="850" alt="Measured 98-atom FC3 times and controlled CPU memory optimization">

- Graphene, 5,000 atoms (20,000 orbitals): Γ-only energy and forces in 638 s, eight CPU threads, peak RSS 15.94 GiB.
- 1,152 atoms, paired same-node CPU evaluation: 6.48× faster and 85.0% less peak RAM after streaming optimization.
- RTX 3060, 3,200 atoms: hybrid CPU/GPU 193.2 s versus 438.8 s on CPU in the same test; force difference below 7×10⁻¹⁴ eV/Å.
- FC3, 98 atoms: 62.42 s (5 Å cutoff) or 149.69 s (ninth distinct radial shell), eight CPU cores.

The [Ouyang et al. paper](https://doi.org/10.1088/0256-307X/37/12/126301) reports 5.5 days on 40 cores for DFT anharmonic IFCs of 98-atom graphene and about 5 min on 10 cores with a machine-learning potential. Our comparisons are cross-study timings, not matched hardware or accuracy benchmarks. Training and parametrization costs are not included in IFC timings. 5,000 atoms refers to a force evaluation, not a full BTE calculation with a 5,000-atom primitive cell.

## Repository map

| Path | Purpose |
|---|---|
| [src/huckeltherm](src/huckeltherm/) | Installable implementation and frozen models |
| [dist](dist/) | Tested prebuilt RC wheel and checksum |
| [examples](examples/) | Three relaxed structures and example commands |
| [docs](docs/) | User guide PDF, installation, theory, CLI and troubleshooting |
| [benchmarks](benchmarks/) | Compact numerical evidence and provenance |
| [research/mpi](research/mpi/) | Standalone research benchmark, not integrated CLI |
| [tests](tests/) | Opt-in local checks; no GitHub Actions |

## Citation and acknowledgments

Please cite the software version and repository, together with the relevant original EHT, Phonopy and Phono3py papers; see [CITATION.cff](CITATION.cff) and [references](docs/REFERENCES.md). The HuckelTherm, PyYAeHMOP and BandFit articles are in preparation; bibliographic identifiers will be added once published.

Related projects: [PyYAeHMOP](https://github.com/tromer-unb/PyYAeHMOP) · [BandFit](https://github.com/tromer-unb/yaehmop-bandfit).

## License and contributions

MIT for HuckelTherm source, subject to [third-party notices](THIRD_PARTY_NOTICES.md) for redistributed material. See [CONTRIBUTING.md](CONTRIBUTING.md) and [CHANGELOG.md](CHANGELOG.md). No large simulation datasets, credentials or automatic computational workflows are stored here. All expensive calculations are performed on user resources.

