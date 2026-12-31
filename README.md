# NavierStokesSolver

**A 2D incompressible Navier–Stokes solver written from scratch in C++17, validated against three literature benchmarks.**

[![CI](https://github.com/pablourioste/NavierStokesSolver/actions/workflows/ci.yml/badge.svg?branch=new_approach)](https://github.com/pablourioste/NavierStokesSolver/actions/workflows/ci.yml)
![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)
![Method](https://img.shields.io/badge/method-MAC%20%2B%20projection-2ea44f)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow)](LICENSE)
![UPC](https://img.shields.io/badge/UPC-ESEIAAT-orange)

<p align="center">
  <img src="docs/figures/cylinder_wake.gif" width="100%" alt="Vorticity of the vortex street behind a square cylinder at Re = 100, one shedding period in a loop">
</p>
<p align="center"><sub>Vortex street behind a square cylinder at Re = 100: vorticity over one shedding period, computed with this solver.</sub></p>

## Highlights

- **No CFD or linear-algebra library.** Mesh, operators, sparse matrices and conjugate-gradient solvers are all in [`src/`](src/).
- **Three validated problems:** lid-driven cavity, differentially heated cavity and square cylinder, each compared with its reference paper.
- **Verified operators:** second-order convergence on uniform grids with the Method of Manufactured Solutions, checked in CI.
- **Modular:** the energy equation and the immersed obstacle were added without touching the momentum–pressure core.

## Gallery

| Lid-driven cavity, Re = 3200 |
|:---:|
| <img src="docs/figures/lid_Re3200_flow_fields.png" alt="Stream function, vorticity and pressure in the lid-driven cavity at Re = 3200"> |

| Differentially heated cavity, Ra = 10³ to 10⁶ |
|:---:|
| <img src="docs/figures/dhc_fields_overview.png" alt="Isotherms and streamlines of the heated cavity for four Rayleigh numbers"> |

More: [stream function across Re](docs/figures/lid_streamfunction_overview.png) · [centrelines against Ghia et al.](docs/figures/lid_centerline_comparison.png) · [Nusselt benchmark](docs/figures/dhc_benchmark.png) · [recirculation length](docs/figures/cylinder_breuer_recirculation_length.png) · [convergence rates](docs/figures/convergence_rates.png)

## Validation

| Problem | Reference | Agreement |
|---|---|---|
| [Lid-driven cavity](docs/scenarios/lid_driven_cavity.md) | Ghia, Ghia & Shin (1982) | $\psi_{\min}$ within 0.05 / 0.3 / 0.2 / 2.5 % at $Re$ = 100 / 400 / 1000 / 3200 |
| [Heated cavity](docs/scenarios/differentially_heated_cavity.md) | de Vahl Davis (1983) | $\overline{Nu}$ within 1.2 / 2.2 / 4.5 / 2.9 % at $Ra$ = $10^3$ / $10^4$ / $10^5$ / $10^6$ |
| [Square cylinder](docs/scenarios/square_cylinder.md) | Breuer et al. (2000) | $C_D$ within 0.5 % and $L_r$ −0.4 % at $Re = 40$; $St$ +1.4 % at $Re = 100$ |
| [Discrete operators](docs/reference/operators_verification.md) | Manufactured solutions | 2nd order on uniform grids; discrete identities to machine precision |

## Quick start

Needs CMake ≥ 3.15 and a C++17 compiler; OpenMP is optional. Python 3 only for the plots.

```bash
git clone https://github.com/pablourioste/NavierStokesSolver.git
cd NavierStokesSolver
bash run.sh build
tools/run_case.sh lid_driven_cavity 1000 --set ss_tol=1e-5 --threads 1

python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python3 plotters/plot_results.py
```

The commands behind every validated number are in [Getting started, §7](docs/getting_started.md#7-reproducing-the-validated-results).

## How it works

1. **Grid.** Staggered (MAC) finite volumes, with `sinh` stretching near walls and obstacles ([mesh](docs/theory/mesh.md)).
2. **Predictor.** Explicit Adams–Bashforth 2 with central-difference convection.
3. **Pressure.** Poisson equation solved with a warm-started conjugate gradient, Jacobi-preconditioned for the cylinder.
4. **Projection** onto a divergence-free velocity field ([time step in detail](docs/theory/solver.md)).

Boundary conditions cover moving and no-slip walls, uniform and parabolic inlets, open outlets, isothermal and adiabatic walls, and an immersed rectangular obstacle ([details](docs/theory/boundary_conditions.md)).

## Limitations

- Explicit diffusion limits the time step to about $h_{\min}^2/(8\nu)$, which is costly on fine grids.
- The pressure Laplacian drops to first order on stretched grids.
- Two-dimensional and laminar: no turbulence model.

## Documentation

[Index](docs/README.md) · [Getting started](docs/getting_started.md) · [Equations](docs/theory/equations.md) · [Input files](docs/input_reference.md) · [Outputs](docs/outputs.md) · [Code map](docs/reference/code_map.md)

```
src/        C++ solver            docs/       theory, scenarios, reference
input/      one folder per case   output/     results of the validated runs
plotters/   Python figures        tools/      run and check scripts
```

## Citation and license

Cite with [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button). Code under the [MIT license](LICENSE).

---

<sub>**Pablo Urioste** · Aerospace engineering, UPC-ESEIAAT · [GitHub](https://github.com/pablourioste) · [LinkedIn](https://www.linkedin.com/in/pablo-urioste-alarc%C3%B3n-239804235)<br>More projects: [uavtraj-opt](https://github.com/pablourioste/uavtraj-opt) · [SpaceAnalogs](https://github.com/pablourioste/SpaceAnalogs) · [OptiBalloonC](https://github.com/pablourioste/OptiBalloonC) · [atc-advisor](https://github.com/pablourioste/atc-advisor) · [Cubli](https://github.com/NiccoloTonetto/Cubli-Space-challenge-2026)</sub>
