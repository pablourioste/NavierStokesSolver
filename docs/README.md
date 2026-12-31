# NavierStokesSolver — Documentation

Start here. Every question below points to the one page that answers it.

## Where do I find …?

| I want to … | Page |
|---|---|
| build the code and run a first case | [getting_started.md](getting_started.md) |
| define a geometry, mesh it, solve it and view it; every key of `case.toml` | [meshing.md](meshing.md) |
| simulate a flow that changes in time, and animate it | [meshing.md](meshing.md#flows-that-change-in-time) |
| know what is written where | [outputs.md](outputs.md) |
| see the equations solved in each scenario | [theory/equations.md](theory/equations.md) |
| understand the staggered grid, zones and stretching | [theory/mesh.md](theory/mesh.md) |
| see every boundary condition and how it is implemented | [theory/boundary_conditions.md](theory/boundary_conditions.md) |
| understand one time step, class by class | [theory/solver.md](theory/solver.md) |
| run or understand one scenario | [scenarios/](#scenarios) (table below) |
| find which source file does what | [reference/code_map.md](reference/code_map.md) |
| see the discrete operators and their MMS verification | [reference/operators_verification.md](reference/operators_verification.md) |
| know which bugs were fixed and which results they invalidate | [reference/development_log.md](reference/development_log.md) |
| read about the original driver, step by step | [legacy/](legacy/): [algorithm](legacy/algorithm_walkthrough.md), [heated cavity](legacy/dhc_implementation.md), [input files](legacy/input_reference.md) |

## Scenarios

| # | Scenario | Case folder | Equations | Boundary conditions | Reference | Page |
|---|---|---|---|---|---|---|
| 1 | Lid-driven cavity | [lid_driven_cavity](../cases/lid_driven_cavity/case.toml) | continuity + momentum | moving lid $u = 1$; no-slip walls | Ghia et al. (1982) | [lid_driven_cavity.md](scenarios/lid_driven_cavity.md) |
| 2 | Differentially heated cavity | [differentially_heated_cavity](../cases/differentially_heated_cavity/case.toml) | + Boussinesq buoyancy + energy | no-slip walls; $\theta = 1$ west, $\theta = 0$ east, adiabatic top/bottom | de Vahl Davis (1983) | [differentially_heated_cavity.md](scenarios/differentially_heated_cavity.md) |
| 3 | Square cylinder, benchmark | [square_cylinder_breuer](../cases/square_cylinder_breuer/case.toml) | continuity + momentum, immersed obstacle | parabolic inlet, zero-gradient outlet with $p = 0$, no-slip walls and cylinder | Breuer et al. (2000) | [square_cylinder.md](scenarios/square_cylinder.md) |
| 3b | Square cylinder, variant | [square_cylinder](../cases/square_cylinder/case.toml) | 〃 | uniform inlet, otherwise as 3 | none | [square_cylinder.md §9](scenarios/square_cylinder.md#9-the-square_cylinder-variant) |

Literature data and configurations for the cylinder:
[scenarios/square_cylinder_benchmarks.md](scenarios/square_cylinder_benchmarks.md).

Every scenario page follows the same structure: **1** physical problem
(with a sketch) · **2** governing equations · **3** boundary and initial
conditions · **4** numerical set-up (the case file and the settings of the
validated runs) · **5** code path (which functions run, with links) ·
**6** how to run · **7** outputs and post-processing · **8** validation
results · **9** known limitations · **10** references.

## Suggested reading order

1. [getting_started.md](getting_started.md) — get a case running.
2. [theory/equations.md](theory/equations.md) → [theory/mesh.md](theory/mesh.md)
   → [theory/boundary_conditions.md](theory/boundary_conditions.md)
   → [theory/solver.md](theory/solver.md) — how the method works.
3. The scenario pages, in order 1 → 3: each adds one ingredient (buoyancy
   and a transported scalar; then open boundaries and an immersed body).
4. [reference/](reference/) when you need the detail behind a specific
   function.

## Conventions

- All quantities are non-dimensional, with $\rho = 1$.
- **Validated runs** are the stored results in `output/`. Their settings can differ
  from the case files; each scenario page lists both.

| Symbol | Meaning |
|---|---|
| $u, v$ | velocity components in $x, y$ |
| $p$ | pressure (kinematic, $\rho = 1$) |
| $\theta$ | non-dimensional temperature $(T - T_c)/(T_h - T_c)$ |
| $Re, Ra, Pr$ | Reynolds, Rayleigh, Prandtl numbers |
| $L, H$ | domain length and height |
| $D$ | cylinder side; $\beta = D/H$ blockage |
| $N, M$ | number of pressure cells in $x$ and $y$ |
| $h$ | local cell size; $h_{\min}$ the smallest |
| $C_D, C_L$ | drag and lift coefficients |
| $St$ | Strouhal number $fD/U$ |
| $L_r$ | recirculation length behind the cylinder |
| $t^*$ | convective time $tU/D$ |
| $\overline{Nu}$ | mean Nusselt number on the hot wall |
