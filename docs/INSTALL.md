# Installation

## Requirements and release status

The archived working environment was Linux x86_64, Python 3.13.9, NumPy 2.5.3, SciPy 1.18.1, ASE 3.29.0, Phonopy 4.7.2 and Phono3py 4.7.0. The prebuilt wheel was installed with existing dependencies in an isolated target directory and the installed graphene workflow was tested. Fresh dependency resolution, Windows, macOS and other Python versions have not been independently qualified. A Python 3.13 Linux environment is recommended initially. No DFT executable is required for application.

## Pip

Clone this repository, create and activate an environment:

```bash
git clone https://github.com/tromer-unb/HuckelTherm.git
cd HuckelTherm
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install dist/huckeltherm-1.0.0rc1-py3-none-any.whl
huckeltherm --version
huckeltherm run --help
```

Or install directly from the raw wheel URL in the README. The package is not yet registered on PyPI. To install from source use `python -m pip install .`; use `python -m pip install -e .` for development. Source packaging metadata is newly added, not the original tested wheel build system.

## Conda

From repository root:

```bash
conda env create -f environment.yml
conda activate huckeltherm
python -m pip install dist/huckeltherm-1.0.0rc1-py3-none-any.whl
```

Or `conda create -n huckeltherm python=3.13 pip`. Mamba can be substituted for Conda. The YAML creates the environment; pip installs the wheel and dependencies. No native conda package is published.

## Offline or cluster installation

Use a pre-existing scientific environment with the recorded versions, or download wheels with `python -m pip download -d wheelhouse dist/huckeltherm-1.0.0rc1-py3-none-any.whl` on a compatible connected machine. Copy wheelhouse to the cluster, then `python -m pip install --no-index --find-links wheelhouse wheelhouse/huckeltherm-1.0.0rc1-py3-none-any.whl`. If dependencies are already installed, the original smoke test used `--no-index --no-deps --target /path/to/isolated/install` and set PYTHONPATH to that target. Check dependencies before using --no-deps. Verify SHA256 using dist/SHA256SUMS.

## CPU, CUDA and MPI

CPU is the default. Limit OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and MKL_NUM_THREADS to 1 when running independent workers. For CUDA use a Linux NVIDIA device with a compatible driver, CUDA runtime and cuSOLVER shared libraries visible on LD_LIBRARY_PATH. No CuPy is required. Test `huckeltherm force examples/structures/graphene.extxyz --backend cuda --out runs/gpu_test`. Use `--workers 1` for CUDA transport; complete installed CUDA BTE is not yet independently tested. GPU does not silently fall back to CPU. Standalone MPI task distribution uses Open MPI and shared storage; see research/mpi/README.md. Do not run multiple copies of the ordinary CLI into the same output directory.

## Uninstall

`python -m pip uninstall huckeltherm` or remove the isolated environment. Output directories are not removed by uninstall.

