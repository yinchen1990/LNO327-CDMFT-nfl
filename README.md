# LNO327-CDMFT-nfl

Implementation of the DMFT+NORG method for studying the bilayer two-orbital Hubbard model of La₃Ni₂O₇. See the paper: [Non-Fermi liquid and antiferromagnetic correlations with hole doping in the bilayer two-orbital Hubbard model of La₃Ni₂O₇ at zero temperature](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.110.235119).

## Overview

The code implements Dynamical Mean Field Theory (DMFT) with the Natural Orbital Renormalization Group (NORG) impurity solver for a d-p-s-c model on a square lattice. The main computation proceeds in stages within the DMFT self-consistency loop:

- `special/main.cpp` — entry point; initializes MPI, constructs the model, and runs the DMFT loop
- `special/dmft.cpp` — DMFT iteration: computes the local Green's function, extracts bath hybridization, fits bath parameters, calls the NORG solver, updates the self-energy via Pulay mixing, and checks convergence
- `special/norg.cpp` — NORG impurity solver; solves the interacting impurity+bath cluster using Krylov subspace methods
- `special/model.cpp` — dpsc lattice model; computes the k-space Hamiltonian and integrates over the Brillouin zone

## Citation

If you use this code, please cite:

```bibtex
@article{chen2024nonFermiLiquid,
  title = {Non-Fermi liquid and antiferromagnetic correlations with hole doping in the bilayer two-orbital {Hubbard} model of {La}$_3${Ni}$_2${O}$_7$ at zero temperature},
  author = {Chen, Yin and Wang, Jia-Ming and He, Rong-Qiang and Lu, Zhong-Yi},
  journal = {Phys. Rev. B},
  volume = {110},
  issue = {23},
  pages = {235119},
  numpages = {13},
  year = {2024},
  month = {Dec},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevB.110.235119},
  url = {https://journals.aps.org/prb/abstract/10.1103/PhysRevB.110.235119}
}
```
