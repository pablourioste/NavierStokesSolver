# NavierStokesSolver

**Draw a 2D geometry, mesh it automatically and watch the flow develop. A Navier–Stokes solver written from scratch in C++17, validated against three literature benchmarks.**

### [▶ Try it in your browser](https://pablourioste.github.io/NavierStokesSolver/) — nothing to install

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

- **One file per case.** Domain, solids, boundary conditions and physics go in a short [`case.toml`](cases/vortex_street/case.toml), or draw them in the viewer.
- **Automatic mesh** sized from the physics, with a quality report that says what to change.
- **Transient flows.** Watch a run live, then play it back or export a GIF.
- **No CFD or linear-algebra library.** Mesh, operators, sparse matrices and conjugate-gradient solvers are all in [`src/`](src/).
- **Three validated problems:** lid-driven cavity, differentially heated cavity and square cylinder, each compared with its reference paper.
- **Verified operators:** second-order convergence on uniform grids with the Method of Manufactured Solutions, checked in CI.
- **Grid study in one command:** three meshes, observed order and the uncertainty of each result (GCI).

<p align="center">
  <img src="docs/figures/viewer.png" width="100%" alt="The viewer playing back the vorticity behind a square cylinder, with drag and lift histories">
</p>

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

The original version of the driver (tag [`original-driver`](https://github.com/pablourioste/NavierStokesSolver/tree/original-driver)) computed the first three rows; tests check that the present solver reproduces its fields. More checks, among them a backward-facing step, are in [Grid study](docs/meshing.md#grid-study).

## Quick start

**Online.** The [browser version](https://pablourioste.github.io/NavierStokesSolver/) has the same viewer, mesher and solver, on one core of your computer. It keeps nothing when you close it, so download the case file if you want it.

**On your computer.** Needs CMake ≥ 3.15, a C++17 compiler and Python ≥ 3.11, on Linux, macOS or WSL.

```bash
git clone https://github.com/pablourioste/NavierStokesSolver.git
cd NavierStokesSolver
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
./ns build
./ns view              # opens the viewer
```

**In Codespaces.** [Open the repository in a codespace](https://codespaces.new/pablourioste/NavierStokesSolver); it builds the solver and opens the viewer.

Everything also works from the terminal:

```bash
./ns new my_case                    # copy a case, then edit cases/my_case/case.toml
./ns run my_case                    # mesh, solve and draw
./ns animate my_case                # GIF of the saved frames
./ns study my_case                  # how much does the grid matter?
```

| Case | Shows |
|---|---|
| [`vortex_street`](cases/vortex_street/case.toml) | periodic shedding behind a square cylinder |
| [`lid_driven_cavity`](cases/lid_driven_cavity/case.toml), [`l_cavity`](cases/l_cavity/case.toml) | flow driven by a moving wall |
| [`differentially_heated_cavity`](cases/differentially_heated_cavity/case.toml) | natural convection |
| [`backward_step`](cases/backward_step/case.toml), [`two_obstacles`](cases/two_obstacles/case.toml) | channels made with rectangles |
| [`square_cylinder`](cases/square_cylinder/case.toml), [`square_cylinder_breuer`](cases/square_cylinder_breuer/case.toml) | confined cylinder; the benchmark of Breuer et al. |

## How it works

1. **Grid.** Staggered (MAC) finite volumes, refined at walls and solids by the [automatic mesher](docs/meshing.md#mesh-settings).
2. **Predictor.** Explicit Adams–Bashforth 2 with central-difference convection.
3. **Pressure.** Poisson equation solved with a warm-started conjugate gradient, preconditioned with modified incomplete Cholesky.
4. **Projection** onto a divergence-free velocity field ([time step in detail](docs/theory/solver.md)).

Boundary conditions cover moving and no-slip walls, uniform and parabolic inlets, open outlets, isothermal and adiabatic walls, symmetry, and any number of rectangular solids ([details](docs/meshing.md#geometry)).

## Limitations

- Shapes are made of axis-aligned rectangles: no curves or slopes yet.
- Explicit diffusion limits the time step to about $h_{\min}^2/(8\nu)$, which is costly on fine grids.
- The pressure Laplacian drops to first order on stretched grids.
- Two-dimensional and laminar: no turbulence model.

## Documentation

[Index](docs/README.md) · [Getting started](docs/getting_started.md) · [Equations](docs/theory/equations.md) · [Cases, meshes and runs](docs/meshing.md) · [Outputs](docs/outputs.md) · [Code map](docs/reference/code_map.md)

```
src/        C++ solver                      docs/      theory, scenarios, reference
python/     ns command, mesher and viewer   output/    results of the validated runs
cases/      one folder per case             plotters/  figures of the validated runs
web/        browser version                 tests/     pytest suite
```

## Citation and license

Cite with [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button). Code under the [MIT license](LICENSE).

---

<sub>**Pablo Urioste** · Aerospace engineering, UPC-ESEIAAT · [GitHub](https://github.com/pablourioste) · [LinkedIn](https://www.linkedin.com/in/pablo-urioste-alarc%C3%B3n-239804235)<br>More projects: [uavtraj-opt](https://github.com/pablourioste/uavtraj-opt) · [SpaceAnalogs](https://github.com/pablourioste/SpaceAnalogs) · [OptiBalloonC](https://github.com/pablourioste/OptiBalloonC) · [atc-advisor](https://github.com/pablourioste/atc-advisor) · [Cubli](https://github.com/NiccoloTonetto/Cubli-Space-challenge-2026)</sub>
