# mo_water
Thermochemical evolution model of a mushy magma ocean using mixing length theory.

## Overview
This code simulates the thermal and compositional evolution of a magma ocean that is partially molten (a "mushy" magma ocean). Convective heat transport is treated with mixing length theory. At each time step, the equilibrium state of every cell is obtained by Gibbs energy minimization, which provides the melt fraction and the thermodynamic properties needed for the evolution model.

## Code structure
- `mo_system.cpp`: describe the mixing length theory, boundary conditions, and output
- `gcell.cpp`: defines the cell object, holding T, P, and composition of each cell in `mo_system.cpp`.
  - `Gibbsmin_CG()` performs Gibbs energy minimization for the cell and stores all resulting thermodynamic properties, including:
    - melt fraction
    - bulk density, melt density, and solid density
    - adiabatic temperature gradient, heat capacity, and thermal expansivity

## Dependencies
The Gibbs energy minimization and thermodynamic database are based on the code described in:
- Miyazaki & Korenaga (2017, *The Astrophysical Journal*): conjugate gradient minimization
- Miyazaki & Korenaga (2019a, *Journal of Geophysical Research: Solid Earth*): thermodynamic database


## Build and run


## Citation
If you use this code, please cite the preprint (https://arxiv.org/abs/2612.07971) and:
- Miyazaki & Korenaga (2017, *The Astrophysical Journal*)
- Miyazaki & Korenaga (2019a, *Journal of Geophysical Research: Solid Earth*)


## Contact
Yoshi Miyazaki, Rutgers University
