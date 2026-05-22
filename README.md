# LNO327-CDMFT-nfl

C++/MPI implementation of a DMFT (Dynamical Mean-Field Theory) self-consistency loop with a NORG (Natural Orbitals Renormalization Group) impurity solver for the bilayer two-orbital model of La$_3$Ni$_2$O$_7$.

This repository accompanies the paper: Non-Fermi liquid and antiferromagnetic correlations with hole doping in the bilayer two-orbital Hubbard model of La$_3$Ni$_2$O$_7$ at zero temperature, Phys. Rev. B 110, 235119 (2024), doi:10.1103/PhysRevB.110.235119.

## Main components

- `special/main.cpp` — MPI entry point; wires up `Prmtr`, `Model`, and `DMFT`.
- `special/dmft.cpp` — outer DMFT self-consistency loop (Pulay mixing, convergence check, per-iteration logging).
- `special/model.cpp` — bilayer two-orbital Hamiltonian H₀(k) and the Brillouin-zone integral that produces the local Green's function.
- `special/bath.cpp` / `special/hyberr.cpp` — discrete-bath fitting of the hybridization function.
- `special/impurity.cpp` — assembly of the impurity Hamiltonian handed to the solver.
- `special/norg.cpp` — NORG impurity solver (two-stage scheme over NocSpace with iteratively rotated orbitals).
- `special/krylov.cpp`, `crrvec.cpp`, `crrltfun.cpp` — Krylov / continued-fraction routines for the impurity Green's function.
- `general/` — self-contained numerical toolbox (linear algebra, MPI/OMP, MKL wrappers, FFT, Lanczos, Levenberg–Marquardt, ...).
- `randomc/` — Agner Fog's random-number library (used unmodified).

## Build & run

Requires Intel MPI + MKL. Model and solver parameters are hard-coded in `special/prmtr.cpp` — edit there rather than passing CLI flags.

```bash
make compile              # build ./console/exe
mpirun -n 64 ./console/exe
```

Other targets: `make srun` (build + sbatch on SLURM), `make qsub` (Torque/PBS), `make clean`, `make clear` (wipe runtime outputs in `io/`, `bi/`, `tso/`). 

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
