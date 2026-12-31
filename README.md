# NavierStokesSolver

A 2D incompressible Navier–Stokes solver written from scratch in C++17:
finite volumes on a **staggered (MAC) grid**, **fractional-step (projection)
method** with an explicit Adams–Bashforth 2 predictor and a Conjugate
Gradient pressure solver. A case is one text file: any domain made of rectangles
is meshed automatically, solved and drawn, from the command line or the browser.
Three classic problems are set up and validated
against their literature benchmarks.

![Lid-driven cavity at Re = 3200: stream function, vorticity and pressure](docs/figures/lid_Re3200_flow_fields.png)

**Documentation: [docs/README.md](docs/README.md)** — index of every page
(theory, boundary conditions, each scenario, case and output reference,
code map).

---

## Scenarios

| # | Scenario | Physics | Reference | Agreement | Page |
|---|---|---|---|---|---|
| 1 | Lid-driven cavity | flow driven by a sliding lid | Ghia, Ghia & Shin (1982) | $\psi_{\min}$ within 0.05 / 0.3 / 0.2 / 2.5 % at $Re$ = 100 / 400 / 1000 / 3200 | [docs/scenarios/lid_driven_cavity.md](docs/scenarios/lid_driven_cavity.md) |
| 2 | Differentially heated cavity | natural convection, Boussinesq buoyancy + energy equation | de Vahl Davis (1983) | $\overline{Nu}$ within 1.2 / 2.2 / 4.5 / 2.9 % at $Ra$ = $10^3$ / $10^4$ / $10^5$ / $10^6$ | [docs/scenarios/differentially_heated_cavity.md](docs/scenarios/differentially_heated_cavity.md) |
| 3 | Square cylinder in a channel | immersed obstacle, steady wake and vortex shedding | Breuer et al. (2000) | $C_D$ within 0.5 %, $L_r$ −0.4 % at $Re = 40$; onset between $Re$ = 50 and 70 (ref. ≈ 60); $St$ +1.4 % at $Re = 100$ | [docs/scenarios/square_cylinder.md](docs/scenarios/square_cylinder.md) |
| — | Discrete operators | Method of Manufactured Solutions | — | 2nd order on uniform grids; discrete identities to machine precision | [docs/reference/operators_verification.md](docs/reference/operators_verification.md) |

Each scenario page documents the physical problem, the equations, the
boundary and initial conditions, the numerical set-up, the code path, how to
run it, its outputs and its validation results, in that order.

<p>
<img src="docs/figures/lid_streamfunction_overview.png" alt="Lid-driven cavity: stream function across Re" width="100%">
</p>
<p>
<img src="docs/figures/dhc_fields_overview.png" alt="Heated cavity: isotherms and streamlines across Ra" width="100%">
</p>
<p>
<img src="docs/figures/cylinder_breuer_Re100_vorticity.png" alt="Square cylinder: vorticity at Re = 100" width="100%">
</p>

## Quick start

Needs CMake ≥ 3.15, a C++17 compiler and Python ≥ 3.11. From the repository root:

```bash
python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
./ns build             # compile the solver

./ns new demo          # copy a case to cases/demo/case.toml
./ns run demo          # mesh, solve and draw: runs/demo/
```

```bash
./ns view l_cavity     # draw, set boundaries, mesh, run and see the results
./ns study l_cavity    # solve on three grids: order and uncertainty
```

More in [docs/getting_started.md](docs/getting_started.md) and
[docs/meshing.md](docs/meshing.md).

## Method in brief

- **Grid:** staggered MAC grid — $p$ and $\theta$ at cell centres, $u$ and
  $v$ on the cell faces — sized from the physics and graded away from walls, or
  with hand-tuned `sinh` zones
  ([docs/theory/mesh.md](docs/theory/mesh.md)).
- **Time step:** predictor (AB2, central-difference convection) →
  pressure Poisson equation (warm-started, preconditioned CG) → projection to a
  divergence-free field ([docs/theory/equations.md](docs/theory/equations.md),
  [docs/theory/solver.md](docs/theory/solver.md)).
- **Boundary conditions:** fixed and moving walls, uniform and parabolic
  inlets, outlets and symmetry planes, on any stretch of any side; isothermal
  and adiabatic walls; several rectangular solids
  ([docs/theory/boundary_conditions.md](docs/theory/boundary_conditions.md)).
- **One core:** cases are only configuration. Energy and buoyancy join when the
  case asks for them.
- **Post-processing:** VTK fields for ParaView; Python plotters with exact
  discrete stream function and vorticity on the MAC grid, benchmark overlays
  and validation tables; figures as vector PDF (LaTeX-ready) and PNG
  ([docs/outputs.md](docs/outputs.md)).

## Repository layout

```
├── ns                 the command
├── cases/             one folder per case
├── src/core/          C++ solver: time loop, operators, linear solver
├── src/monitors/      forces, profiles, Nusselt number
├── python/nsflow/     ns: mesher, viewer, runs, figures, grid study
├── tests/             pytest suite
├── runs/              your meshes and results (ignored by git)
├── output/            stored validation results
├── plotters/          figures and tables of output/
└── docs/              documentation
```

The program that computed `output/` is kept under the git tag `original-driver`;
the tests check that the current solver reproduces it.

## Limitations and future work

- Fully explicit time stepping: the time step is limited by
  $h_{\min}^2/(8\nu)$, which is restrictive for the heated cavity and for
  fine grids. Implicit diffusion would remove it.
- Solids are rectangles aligned with the grid; curved bodies are not supported.
- Further ideas: incremental pressure correction, a multigrid pressure
  solver, RANS/URANS turbulence modelling ([docs/theory/solver.md §8](docs/theory/solver.md#8-possible-extension-turbulence-modelling-rans--les)).

Details per scenario are in the "Known limitations" section of each scenario
page.

## License

[MIT](LICENSE)
