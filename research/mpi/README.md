# Standalone MPI benchmark

The original research benchmark used Open MPI to distribute 16 deterministic perturbed graphene configurations across ranks and gather through a shared filesystem; no mpi4py or distributed eigensolver. The two scripts are adapted to the installed API and bundled graphene geometry; this adapted form is not yet independently rerun. Original timings and equality checks are in benchmarks/. Run only on your own machine, not GitHub.

From the repository root with HuckelTherm and Open MPI installed:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p runs/mpi/mpi_1
mpirun -np 1 python research/mpi/mpi_tasks.py runs/mpi/mpi_1 8 16
python research/mpi/mpi_collect.py runs/mpi/mpi_1 1 16 0
mkdir -p runs/mpi/mpi_4
mpirun -np 4 python research/mpi/mpi_tasks.py runs/mpi/mpi_4 8 16
python research/mpi/mpi_collect.py runs/mpi/mpi_4 4 16 0
```

Supply measured launcher wall time instead of 0 for timing reports; 0 is a placeholder. Ranks must not exceed task count, and n must divide 24. Use your scheduler's hostfile, allocated cores and shared output filesystem for multinode launches. The standard `huckeltherm run` CLI does not yet support MPI; do not launch multiple independent BTE processes into one output directory.

