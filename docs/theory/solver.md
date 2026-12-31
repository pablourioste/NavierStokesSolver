# The Solver Pipeline — Class by Class

Theory notes on how the discrete equations ([equations.md](equations.md)) are
implemented on the staggered grid ([mesh.md](mesh.md)) as a sequence of C++
classes, each owning one piece of the per-timestep pipeline.

---

## 0. Overview: the per-timestep pipeline

```
 u^n, v^n  (θ^n for the DHC)
     │
     ▼
 1. MomentumSolver::advance                  predictor, interior nodes only
       u* = u^n + dt·[3/2 R^n − 1/2 R^{n−1}],   R = ν∇²u − (u·∇)u   (AB2)
     │
 2. addBuoyancy                              energy only:  v* += dt·g·(θ^n − θ_ref)
     │
 3. MomentumSolver::applyBoundaryConditions  walls, inlets, solids on u*
     │
 4. PressurePoissonSystem + MicPcg           projection
       b = −(ρ/dt)·(∇·u*)·V   →   solve A p = b   (A = −∇², SPD)
       u^{n+1} = u* − (dt/ρ)·∇p              interior nodes only
     │
 5. MomentumSolver::applyBoundaryConditions  reset boundary nodes
     │
 6. EnergySolver::advance                    energy only:  θ^{n+1} = θ^n + dt·[∇²θ − ∇·(u^{n+1}θ)]  (AB2)
     │
 7. Monitor::record                          forces, if the case asks for them
     │
     ▼
 u^{n+1}, v^{n+1}, p^{n+1}, θ^{n+1}          every 100 steps: ‖Δu‖∞/dt vs steady_tol, NaN check
```

- **Step 3 matters.** The pressure equation must see the prescribed
  boundary fluxes, not the predictor's values on boundary/obstacle nodes —
  see [boundary_conditions.md §8](boundary_conditions.md#8-when-the-conditions-are-applied-in-a-time-step).
- **Order matters.** Buoyancy is injected into $v^*$ *after* the momentum
  predictor and *before* the pressure solve, so the projection step makes the
  **final** field divergence-free **including** the buoyant forcing. The
  energy equation is advanced *last*, using the already-corrected,
  divergence-free velocity — keeping scalar transport consistent with a
  solenoidal flow field.
- This ordering is also why the DHC extension (steps 2 and 6) never had
  to modify `MomentumSolver` or `PressurePoissonSystem` — see §5.
- Driving loop: [src/core/Simulation.cpp](../../src/core/Simulation.cpp). Where every
  boundary condition is enforced: [boundary_conditions.md](boundary_conditions.md).

---

## 1. Discrete operators — the shared building blocks

Four small, independently-testable classes implement the discrete spatial
operators, each used by one or more solvers above:

| Operator | Maps | Discretization | Class |
|---|---|---|---|
| Laplacian $\nabla^2$ | P → P | FVM, 2nd-order (2nd-order only on **uniform** meshes — see caveat below) | [`LaplaceOperator`](../../src/core/operators/LaplaceOperator.hpp) |
| Gradient $\nabla$ | P → (U,V) | FD, 2nd-order centered | [`GradientOperator`](../../src/core/operators/GradientOperator.hpp) |
| Divergence $\nabla\cdot$ | (U,V) → P | FVM, 2nd-order (outward-flux integration) | [`DivergenceOperator`](../../src/core/operators/DivergenceOperator.hpp) |
| Diffusion $\nu\nabla^2$ | (U,V) → (U,V) | FD, 2nd-order + ghost-cell walls | [`DiffusionOperator`](../../src/core/operators/DiffusionOperator.hpp) |

- `GradientOperator` and `DivergenceOperator` are purely geometric — no
  `dt`/`ρ` factors. `PressurePoissonSystem` applies those factors itself
  when assembling the RHS and projecting (§3).
- `DiffusionOperator` is reused directly by `MomentumSolver` (§2); its ghost
  values are supplied once at construction from the boundary data.
- **Verification:** [`operator_verify`](../../src/verification/verify_operators.cpp)
  checks every operator against a Method of Manufactured Solutions (MMS):
  a known analytic field is differentiated by hand, the discrete operator is
  applied to its sampled values, and the error is measured at increasing mesh
  resolution. `plotters/plot_convergence.py` turns
  `output/verification/data/convergence.csv` into
  `output/verification/figures/convergence_rates.{pdf,png}`, expecting a
  slope of ≈2.0 (2nd order) in log-log error-vs-$h$ plots.
- **Stretched meshes:** the truncation error of the Laplacian alone is
  first order there (Suite 10 of
  [operators_verification.md](../reference/operators_verification.md)), but the
  computed flow keeps second order. The stencil must stay as it is: see
  [mesh.md §4](mesh.md#4-mesh-stretching-refinement).

---

## 2. `MomentumSolver`: the predictor step

[src/core/MomentumSolver.hpp](../../src/core/MomentumSolver.hpp) /
[.cpp](../../src/core/MomentumSolver.cpp) — implements
$u^* = u^n + \Delta t\,[\nu\nabla^2 u - (u\cdot\nabla)u]$ (and the `v`
analogue).

- **Construction** ([MomentumSolver.cpp](../../src/core/MomentumSolver.cpp)):
  reads the wall boundary data once and derives the ghosts used by
  every wall-adjacent stencil for the rest of the run
  (`u_ghost_north/south`, `v_ghost_west/east`), node by node, via
  [`wall_ghosts`](../../src/core/mesh/WallGhost.hpp). A
  `DiffusionOperator` is constructed with these same ghosts and owned as a
  member, so the diffusive part of the stencil is never duplicated.
- **Diffusion:** delegated entirely to `DiffusionOperator` (§1) — 2nd-order
  finite differences on the non-uniform grid, ghost-cell image method at
  walls.
- **Convection:** selectable at construction,
  `ConvectionScheme::CDS` (central, 2nd order, can oscillate at high cell
  Peclet number) or `ConvectionScheme::UPWIND` (1st order, more diffusive but
  unconditionally stable with respect to convection).
- **`uRHS`/`vRHS`** ([MomentumSolver.cpp](../../src/core/MomentumSolver.cpp)): compute diffusion − convection
  at one interior node; only interior nodes are updated by `advance` —
  boundary nodes retain their prescribed values.
- **Time advance** ([MomentumSolver.cpp](../../src/core/MomentumSolver.cpp)):
  Adams–Bashforth 2, falling back to Euler on the very first call (no
  previous-step RHS buffer yet) — see [equations.md §4](equations.md#4-time-integration).
  Nodes on or inside an immersed obstacle are skipped.
- **`applyBoundaryConditions`** ([MomentumSolver.cpp](../../src/core/MomentumSolver.cpp))
  is called once before the first `advance()`, then twice per step: right
  after `advance()` (so the pressure equation sees the prescribed boundary
  fluxes) and after the projection. What it sets on each side is listed in
  [boundary_conditions.md §3](boundary_conditions.md#3-velocity-normal-component-nodes-on-the-boundary).

---

## 3. `PressurePoissonSystem`: the elliptic constraint

[src/core/PressurePoissonSystem.hpp](../../src/core/PressurePoissonSystem.hpp) /
[.cpp](../../src/core/PressurePoissonSystem.cpp) — assembles and solves
$\nabla^2 p = (\rho/\Delta t)\nabla\cdot u^*$, then projects.

Per-step usage (also see §0 diagram):
```cpp
poisson.setVelocityFields(u, v);
Vector b = poisson.computeRHS(dt, rho);
if (!has_outlet) b[first_fluid_cell] = 0.0;   // keep the pinned row consistent
p = mic->solve(b, p);                         // warm-started, see §4
poisson.projectVelocity(p, dt, rho, u, v);
```

- **`assembleMatrix`** ([PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp)):
  builds the discrete Laplacian as a list of `Triplet{row, col, value}`
  (Eigen-compatible layout, see the comment in
  [PressurePoissonSystem.hpp](../../src/core/PressurePoissonSystem.hpp)), delegating
  the actual FVM stencil to `LaplaceOperator` (§1). Built **once** per case
  (the matrix doesn't change — only the RHS does, every step).
- **Singular system / pinning**
  ([PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp)):
  with homogeneous Neumann conditions on every wall (a closed cavity has no
  pressure outlet), the discrete Laplacian is singular — constant pressure
  solves $\nabla^2 p = 0$ trivially, so the matrix has a 1D null space.
  `pinReference` regularizes this by forcing row **and column** of the first
  fluid cell to the identity (`p = 0` there), not just the diagonal: zeroing only
  the diagonal would leave the matrix inconsistent with a zeroed RHS and was a
  real bug fixed during development (see
  [development_log.md](../reference/development_log.md)). A case with an outlet is
  not pinned: the outlet already fixes the constant
  ([boundary_conditions.md §5](boundary_conditions.md#5-pressure)).
- **`computeRHS`** ([PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp)):
  integrates the predictor's divergence over each cell by outward-normal
  flux summation (FVM), reusing the same staggered index mapping as `mesh.md §2`:
  $$
  b_P = -\frac{\rho}{\Delta t}\Big[u^*_E S_e - u^*_W S_w + v^*_N S_n - v^*_S S_s\Big]
  $$
  The minus sign matches the positive-definite matrix ($A\,p \approx -V\nabla^2 p$),
  so $A\,p = b$ is the discrete form of $\nabla^2 p = (\rho/\Delta t)\,\nabla\cdot\mathbf{u}^*$.
- **`projectVelocity`** ([PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp)):
  applies the correction
  $u_{next} = u^* - (\Delta t/\rho)(p_E - p_W)/\text{dist}_{EW}$ (and the `v`
  analogue) at interior velocity nodes only; boundary nodes are left
  untouched, preserving their prescribed values.

---

## 4. The linear solver: warm-started Conjugate Gradient

- [`MicPcg`](../../src/core/linear/MicPcg.hpp) solves the symmetric
  positive-definite system `A·p = b` built above: Conjugate Gradient with a
  modified incomplete Cholesky preconditioner, serial.
- **Warm start:** the initial guess is the pressure of the **previous time
  step**. It changes little from one step to the next, which cuts the number of
  iterations.
- `CSRMatrix::fromTriplets` converts the assembled triplets into
  compressed-sparse-row storage once per run.
- Steps whose pressure solve hits the iteration cap are counted in
  `summary.json` (`unconverged_pressure_solves`).
- Plain `CG` and Jacobi-preconditioned `PCG`
  ([Solvers.cpp](../../src/core/linear/Solvers.cpp)) are the solvers of the
  original driver, which computed the validated runs. They stop at
  $\lVert r\rVert_2 < 10^{-6}\lVert b\rVert_2$ and remain so that the
  regression tests can reproduce those results.

---

## 5. `EnergySolver` + `Buoyancy.hpp`: bolting on a new transported scalar

This pair is the template for **extending** the solver with any new
advected/diffused scalar without touching the momentum/pressure core — worth
reading even if you don't care about heat transfer specifically.

- **[`EnergySolver`](../../src/core/EnergySolver.hpp)** mirrors `MomentumSolver`'s
  structure almost line for line, but for a scalar living on the **pressure**
  grid (cell-centered, like $p$) rather than on a velocity face:
  - Construction ([EnergySolver.cpp](../../src/core/EnergySolver.cpp)):
    reads per-wall temperature BC type/value from `pMesh.bound_*_T`.
  - Convective flux ([`tRHS`](../../src/core/EnergySolver.cpp)): because
    $\theta$ sits on P and the staggered velocities already sit exactly on P's
    faces, the face-normal velocity needed for the flux requires **no
    interpolation** — `u[uIdx(i+1,j)]` is already the east-face velocity of
    cell $(i,j)$. Upwind (default, recommended at high Rayleigh number) or
    CDS, same as momentum.
  - Diffusive term: 2nd-order FD with the same ghost-cell image method as
    `DiffusionOperator` (§1), but with isothermal/adiabatic ghost formulas
    instead of velocity ones (see [boundary_conditions.md §6](boundary_conditions.md#6-temperature-dhc-only)).
  - Time advance ([`advance`](../../src/core/EnergySolver.cpp)): identical AB2
    scheme and Euler-start fallback as `MomentumSolver::advance`.
- **[`Buoyancy.hpp`](../../src/core/Buoyancy.hpp)** (`addBuoyancy`, header-only):
  a free function, not a class — called explicitly from the time loop between
  the momentum predictor and the pressure solve (§0). It:
  1. Linearly interpolates $\theta$ (on P) to each interior V-node (between
     the two adjacent P cells) since buoyancy acts on the $v$-velocity, which
     lives on a different grid than $\theta$.
  2. Adds `dt·Ra·Pr·θ_v` to that V-node — **only interior nodes** (`l=2..M`),
     leaving wall (no-penetration) V-nodes untouched.
- **Why this design works without touching the core:** `MomentumSolver` and
  `PressurePoissonSystem` have no knowledge of buoyancy or temperature at
  all — buoyancy is injected as a plain increment on an already-public
  velocity vector, and the pressure projection downstream automatically
  re-enforces incompressibility on the buoyancy-modified field. To add a
  different transported scalar (concentration, salinity, …), the same
  three-piece pattern applies: (1) a cell-centered AB2 scalar solver mirroring
  `EnergySolver`, (2) a small header-only coupling function mirroring
  `Buoyancy.hpp` that injects its source term into the predictor before the
  pressure solve, (3) a one-line call in the time loop — no change to
  `MomentumSolver` or `PressurePoissonSystem`.

---

## 6. Stability: this is a fully explicit scheme

- Both the momentum predictor and the energy update are **explicit** in time;
  only the pressure equation is solved implicitly (as a constraint).
- The time step is therefore limited by the explicit diffusion and
  convection limits given in [equations.md §6](equations.md#6-stability-of-the-explicit-scheme),
  $\Delta t \lesssim h_{\min}^2/(8\,\max(\nu,\alpha))$ and
  $\Delta t \lesssim h_{\min}/|\mathbf{u}|_{\max}$.
- Lid-driven cavity and cylinder: $\nu = 1/Re$ is small, `dt ~ 1e-3` is
  stable on the grids used here (except $Re = 100$ on the 120×120 cavity grid,
  which needs `dt = 3e-4`).
- Differentially heated cavity: $\nu = Pr$ and $\alpha = 1$ are $O(1)$, so
  `dt ~ 1e-5` or smaller is needed — the lid-cavity `dt` diverges to NaN
  (the CG solve fails first). Validated settings:
  [../scenarios/differentially_heated_cavity.md](../scenarios/differentially_heated_cavity.md).

---

## 7. The immersed solid obstacle (Square Cylinder scenario)

How interior solids fit into the same core and the same time step (§0).

- **Marking solid cells**: `load_case` flags the cells of each solid as
  `is_solid`, with its `solid_id`. `close_solid_interfaces`
  ([Grid.cpp](../../src/core/mesh/Grid.cpp)) then sets the boundary flags at every
  fluid/solid interface, as at the edge of the domain. The mesher has already put
  a grid line on every edge of the solid.
- **Pressure**: `LaplaceOperator` already looped per-cell checking `bc_*`
  flags to decide whether to add a neighbor's contribution — a solid cell
  only needed a 2-line early return (trivial identity row, decoupling its
  pressure value), and fluid cells adjacent to the obstacle automatically get
  a zero-flux face there with no other change. `DivergenceOperator` gets the
  same kind of early return (solid cells contribute no divergence).
- **Momentum (the part that needed real new logic)**: unlike the pressure
  operator, `DiffusionOperator` and `MomentumSolver::uRHS/vRHS` never checked
  `bc_*` — they used raw index-range comparisons against the *global* mesh
  extent to decide between reading a real neighbor or using the wall
  ghost-image formula. Extending this to an *interior* obstacle required a
  shared helper,
  [`src/core/mesh/ObstacleMask.hpp`](../../src/core/mesh/ObstacleMask.hpp)
  (`uNodeBlocked`/`vNodeBlocked`/`uNodeOnObstacleSurface`/`vNodeOnObstacleSurface`),
  queried at every neighbor lookup: if a U/V neighbor falls strictly inside
  the solid block, the stencil now falls into the *same* ghost-image branch
  already used for outer walls, just referencing the face between the
  two cells instead of the edge of the domain. Without solids every one of these
  branches is inactive.
- **Obstacle-surface velocity nodes**: `MomentumSolver::applyBoundaryConditions`
  gained a second pass, zeroing any U/V node that sits exactly on the
  fluid/solid interface (no-penetration) — same treatment as the outer-wall
  boundary nodes, just driven by `uNodeOnObstacleSurface`/`vNodeOnObstacleSurface`
  instead of a fixed index.
- **Inlet/outlet**: see [boundary_conditions.md](boundary_conditions.md).
- **Forces**: [`ObstacleForces`](../../src/monitors/ObstacleForces.hpp)
  surface-integrates pressure and viscous shear over the obstacle's 4 flat
  faces using the fluid-side cell values (never the solid cell's pinned,
  physically meaningless pressure) into `Cd`/`Cl`.

---

## 8. Possible extension: turbulence modelling (RANS / LES)

The solver currently resolves laminar flow only. A natural extension is an
eddy-viscosity turbulence model, either RANS (Spalart–Allmaras or $k$–$\omega$
SST) or LES (Smagorinsky or dynamic Smagorinsky). Both replace the molecular
viscosity with an effective one, $\nu_{\mathrm{eff}} = \nu + \nu_t$. The
architecture already supports most of this:
- The extra transported scalars of a RANS model ($\tilde\nu$, or $k$ and
  $\omega$) are cell-centred like $\theta$, so they could reuse the
  `EnergySolver` pattern of §5. That means upwind convection, ghost-cell walls
  and AB2, added to the time loop without touching the pressure projection.
- An LES model needs no extra transport equation: $\nu_t = (C_s\Delta)^2|\bar S|$
  is computed from the resolved strain rate at each step.

The main code change is in `DiffusionOperator`, which today assumes a
constant scalar `nu_`. It would need a spatially varying $\nu_t$ interpolated
to the staggered faces. It would also need the full stress divergence
$\nabla\cdot[\nu_{\mathrm{eff}}(\nabla\mathbf{u}+\nabla\mathbf{u}^{\mathsf T})]$,
because the transpose term no longer vanishes when the viscosity varies in
space.

Three numerical constraints follow from the current design (§6):
- The fully explicit scheme ties the time step to
  $\Delta x^2/\nu_{\mathrm{eff}}$, and $\nu_t$ is often orders of magnitude
  larger than $\nu$. This makes implicit diffusion close to a prerequisite.
- The stiff source and destruction terms of $k$–$\omega$ need a point-implicit
  treatment to keep $k,\omega>0$.
- Wall-resolved models require $y^+\lesssim 1$, which the existing `sinh`
  stretching can provide, and the flow keeps second order on such grids
  (see [mesh.md](mesh.md)). Spalart–Allmaras and SST also need the wall
  distance field.

Finally, LES is intrinsically three-dimensional: 2D turbulence has an inverse
energy cascade, so a 2D LES is not physically meaningful. The realistic
targets for this 2D code are therefore steady RANS and unsteady RANS (URANS).
A good benchmark is the square cylinder at $Re = 22\,000$ (Lyn et al. 1995),
which extends the existing Square Cylinder scenario. A genuine LES would
require a spanwise direction, i.e. a 3D extension of the mesh and operators.

---

## Key files quick-reference

| Piece | Header | Implementation |
|---|---|---|
| Mesh generation | [src/core/mesh/Grid.hpp](../../src/core/mesh/Grid.hpp) | [src/core/mesh/Grid.cpp](../../src/core/mesh/Grid.cpp) |
| Operators | `src/core/operators/*.hpp` | `src/core/operators/*.cpp` |
| Momentum predictor | [src/core/MomentumSolver.hpp](../../src/core/MomentumSolver.hpp) | [src/core/MomentumSolver.cpp](../../src/core/MomentumSolver.cpp) |
| Pressure / projection | [src/core/PressurePoissonSystem.hpp](../../src/core/PressurePoissonSystem.hpp) | [src/core/PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp) |
| Linear solver | [src/core/linear/Solvers.hpp](../../src/core/linear/Solvers.hpp) | [src/core/linear/Solvers.cpp](../../src/core/linear/Solvers.cpp) |
| Energy equation | [src/core/EnergySolver.hpp](../../src/core/EnergySolver.hpp) | [src/core/EnergySolver.cpp](../../src/core/EnergySolver.cpp) |
| Buoyancy coupling | [src/core/Buoyancy.hpp](../../src/core/Buoyancy.hpp) | header-only |
| Obstacle-mask helpers | [src/core/mesh/ObstacleMask.hpp](../../src/core/mesh/ObstacleMask.hpp) | header-only |
| Drag/lift/Strouhal | [src/monitors/ObstacleForces.hpp](../../src/monitors/ObstacleForces.hpp) | [src/monitors/ObstacleForces.cpp](../../src/monitors/ObstacleForces.cpp) |
| Time loop | [Simulation.hpp](../../src/core/Simulation.hpp) | [src/core/Simulation.cpp](../../src/core/Simulation.cpp) |
| Operator verification (MMS) | — | [src/verification/verify_operators.cpp](../../src/verification/verify_operators.cpp) |
