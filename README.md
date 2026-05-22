# LNO327-CDMFT-nfl

This code studies the bilayer two-orbital Hubbard model of La$_3$Ni$_2$O$_7$ using DMFT (Dynamical Mean-Field Theory) with a NORG (Natural Orbitals Renormalization Group) impurity solver, written in C++ with MPI parallelization.

The results are reported in: Non-Fermi liquid and antiferromagnetic correlations with hole doping in the bilayer two-orbital Hubbard model of La$_3$Ni$_2$O$_7$ at zero temperature, Phys. Rev. B 110, 235119 (2024), doi:10.1103/PhysRevB.110.235119.

## Main components

- `special/main.cpp` — program entry point; initializes MPI and launches the `DMFT` solver with `Prmtr` and `Model`.
- `special/dmft.cpp` — DMFT self-consistency loop: iterates until self-energy convergence using Pulay mixing, with per-iteration logging.
- `special/model.cpp` — constructs the bilayer two-orbital Hamiltonian H₀(k) and performs the Brillouin-zone integration for the local Green's function.
- `special/bath.cpp` / `special/hyberr.cpp` — fits a discrete bath to the target hybridization function.
- `special/impurity.cpp` — builds the impurity+bath Hamiltonian passed to the NORG solver.
- `special/norg.cpp` — NORG impurity solver: two-stage diagonalization over NocSpace with iteratively rotated natural orbitals.
- `special/krylov.cpp`, `crrvec.cpp`, `crrltfun.cpp` — Krylov subspace and continued-fraction methods for computing the impurity Green's function.
- `general/` — numerical utility library (BLAS/LAPACK via MKL, MPI/OMP helpers, Lanczos eigensolver, Levenberg–Marquardt fitting, ...).

## Build & run

Compilation requires Intel MPI and MKL. All physical and solver parameters are defined in `special/prmtr.cpp`; there are no command-line flags.

```bash
make compile              # build ./console/exe
mpirun -n 64 ./console/exe
```

Additional targets: `make srun` (build and submit via sbatch), `make qsub` (Torque/PBS), `make clean`, `make clear` (remove runtime output in `io/`, `bi/`, `tso/`).

## Citation

```bibtex
@article{chen2024nonFermiLiquid,
  title   = {Non-Fermi liquid and antiferromagnetic correlations with hole doping in the bilayer two-orbital {Hubbard} model of {La}$_3${Ni}$_2${O}$_7$ at zero temperature},
  author  = {Chen, Yin and Wang, Jia-Ming and He, Rong-Qiang and Lu, Zhong-Yi},
  journal = {Phys. Rev. B},
  volume  = {110},
  issue   = {23},
  pages   = {235119},
  year    = {2024},
  month   = {Dec},
  publisher = {American Physical Society},
  doi     = {10.1103/PhysRevB.110.235119},
  url     = {https://link.aps.org/doi/10.1103/PhysRevB.110.235119}
}
```
