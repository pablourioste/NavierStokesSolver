# Boundary Conditions — Types and Implementation

This page is the single reference for **every boundary condition the solver
supports**: what it imposes on each variable ($u$, $v$, $p$, $\theta$) and where
in the code it is enforced. How to write them in a case file is in
[../meshing.md](../meshing.md#geometry). The scenario pages
([../scenarios/](../scenarios/)) only list *which* conditions each problem uses.

Related pages: [equations.md](equations.md) (the equations these conditions
close), [mesh.md](mesh.md) (where the variables live on the staggered grid),
[solver.md](solver.md) (the order of operations in a time step).

---

## Contents

1. [Where boundary conditions are specified](#1-where-boundary-conditions-are-specified)
2. [Boundary-condition types](#2-boundary-condition-types)
3. [Velocity: normal component](#3-velocity-normal-component-nodes-on-the-boundary)
4. [Velocity: tangential component (ghost-cell image method)](#4-velocity-tangential-component-ghost-cell-image-method)
5. [Pressure](#5-pressure)
6. [Temperature](#6-temperature-dhc-only)
7. [Immersed solid obstacle](#7-immersed-solid-obstacle-square-cylinder-only)
8. [When the conditions are applied in a time step](#8-when-the-conditions-are-applied-in-a-time-step)
9. [Summary per scenario](#9-summary-per-scenario)
10. [Limitations](#10-limitations-what-is-not-implemented)

---

## 1. Where boundary conditions are specified

In `[[boundary]]` entries of `case.toml`, one per stretch of a side, and in
`[[solid]]` entries for the surfaces of the solids. The mesher turns each entry
into a range of faces in `mesh.json`. `load_case`
([CaseSetup.cpp](../../src/core/CaseSetup.cpp)) gives every face its own
`BoundaryFace`: `bound_west/east/south/north` for the velocity and `bound_*_T`
for the temperature ([Grid.hpp](../../src/core/mesh/Grid.hpp)).

---

## 2. Boundary-condition types

| In `case.toml` | `BCType` | $u_n$ (normal) | $u_t$ (tangential) | $p$ | $\theta$ |
|---|---|---|---|---|---|
| `wall` | `WALL_ADIABATIC`, or `WALL_FIXED_VALUE` if it moves | $0$ | `velocity`, 0 by default | $\partial p/\partial n = 0$ | `temperature`, or $\partial\theta/\partial n = 0$ |
| `inlet` | `INLET` | `velocity`, uniform or $4U_{\max}(s-s_0)(s_1-s)/(s_1-s_0)^2$ | `velocity`, 0 by default | $\partial p/\partial n = 0$ | `temperature` |
| `outlet` | `OUTLET` | corrected by the pressure | $\partial u_t/\partial n = 0$ | $p = 0$ | $\partial\theta/\partial n = 0$ |
| `symmetry` | `SYMMETRY` | $0$ | $\partial u_t/\partial n = 0$ | $\partial p/\partial n = 0$ | $\partial\theta/\partial n = 0$ |

$s$ runs along the side and $[s_0, s_1]$ is the open part of the inlet. In the
`bound_*_T` lists a fixed temperature is `WALL_ISOTHERMAL`.

---

## 3. Velocity: normal component (nodes on the boundary)

On the staggered grid the **normal** velocity of each outer side is stored
*on* the side itself: $u$-nodes $k = 1$ and $k = N{+}1$ lie on the WEST and
EAST sides, $v$-nodes $l = 1$ and $l = M{+}1$ on the SOUTH and NORTH sides
([mesh.md §2](mesh.md#2-three-meshes-one-geometry)). These nodes are not
unknowns: they are overwritten by
[`MomentumSolver::applyBoundaryConditions`](../../src/core/MomentumSolver.cpp)
and the projection never corrects them.

| Type of the face | Value set, on any side |
|---|---|
| `wall`, `symmetry` | $0$ |
| `inlet` | the inlet velocity of that face |
| `outlet` | left to the projection, which corrects it with $p = 0$ beyond the face |

Values are taken **face by face**, so conditions can change along a side and the
inlet can have a profile.

---

## 4. Velocity: tangential component (ghost-cell image method)

The **tangential** velocity is not stored on the side: the last $u$-node row
lies half a cell inside the SOUTH/NORTH walls, and the last $v$-node column
half a cell inside the WEST/EAST walls. Their diffusion and convection
stencils need a value beyond the wall, supplied by an **image (ghost) node**
mirrored across the wall:

$$
\phi_{ghost} = 2\,\phi_{wall} - \phi_P, \qquad
\Delta_{P\to ghost} = 2\,(\text{distance from } P \text{ to the wall})
$$

so that the linear interpolation between $P$ and its ghost gives exactly
$\phi_{wall}$ at the wall. The second derivative at the wall-adjacent node
then reads, with $h$ = distance to the wall,

$$
\frac{\partial^2\phi}{\partial y^2}\bigg|_P \approx
\frac{2}{\Delta_n + 2h}\left[\frac{\phi_N-\phi_P}{\Delta_n} -
\frac{\phi_P-(2\phi_{wall}-\phi_P)}{2h}\right].
$$

> Using $\phi_{ghost} = \phi_{wall}$ (without the factor 2) gives the wrong
> wall condition; this was one of the early bugs, see
> [../reference/development_log.md](../reference/development_log.md).

The condition is chosen node by node in the `MomentumSolver` constructor by
[`wall_ghosts`](../../src/core/mesh/WallGhost.hpp), so it can change along a side:

| Type of the face | Ghost of the tangential velocity |
|---|---|
| moving `wall` | $2\,\phi_{wall} - \phi_P$ (e.g. $\phi_{wall} = U_{lid} = 1$) |
| `wall` at rest | $-\phi_P$ |
| `inlet` | $2\,\phi_{wall} - \phi_P$ with the tangential inlet velocity, 0 by default |
| `symmetry`, `outlet` | $\phi_P$: zero normal gradient |

A tangential node lies between two faces. A wall or inlet face wins over a free
one, and two different fixed values are averaged by face width.

Consequences worth knowing:

- After the projection, an outlet face is corrected with the pressure, with
  $p = 0$ at the ghost node beyond it, like any interior face. The outlet cells
  are therefore divergence-free too.
- The original driver imposed $v = 0$ at the outlet and copied
  the normal velocity after the projection. `nssolve` reproduces that, and the
  original node positions ([mesh.md](mesh.md)), with `"original_scheme": true`
  in `run.json`. The regression tests use it. The cylinder outlet is far enough
  downstream (37 $D$) for the results not to depend on this choice.

---

## 5. Pressure

Pressure needs no input line of its own: its condition follows from the type
of each side, inside
[`LaplaceOperator::assembleToTriplets`](../../src/core/operators/LaplaceOperator.cpp)
(called by `PressurePoissonSystem::assembleMatrix`).

**Walls and inlets — homogeneous Neumann, $\partial p/\partial n = 0$.**
In the projection method the normal velocity on these sides is already
prescribed and is never corrected, so the pressure gradient across them must
not act: the boundary face is simply left out of the stencil (no
off-diagonal entry, no diagonal contribution).

**Outlet — Dirichlet, $p = 0$ beyond the outlet face.** The face still
contributes $a_{face} = S/\Delta$ to the diagonal but gets no off-diagonal
entry. The outlet pressure is always 0, so the right-hand side needs no term.

**Reference pressure.** Without an outlet the matrix is singular, because $p$ is
defined up to a constant. `Simulation::run` then fixes $p = 0$ in the first
fluid cell, zeroing its row *and* column so that the matrix stays symmetric
([`LaplaceOperator::pinReference`](../../src/core/operators/LaplaceOperator.cpp)),
and sets that entry of the right-hand side to 0 every step. With an outlet
nothing is pinned.

---

## 6. Temperature (DHC only)

Temperature $\theta$ lives at P-cell centres, like pressure. It is solved when
`equations` includes `"energy"`. **A wall without `temperature` is adiabatic.**

[`EnergySolver::tRHS`](../../src/core/EnergySolver.cpp) applies them with the
same image method as the velocity
([EnergySolver.cpp](../../src/core/EnergySolver.cpp)):

| Type | Ghost value | Imposes |
|---|---|---|
| `WALL_ISOTHERMAL` | $\theta_{ghost} = 2\theta_w - \theta_P$, distance $2h$ | $\theta = \theta_w$ on the wall (Dirichlet) |
| `WALL_ADIABATIC` | $\theta_{ghost} = \theta_P$ | $\partial\theta/\partial n = 0$ (no heat flux) |

Walls let no flow through, so they need no convective ghost. An inlet brings in
fluid at its `temperature`, and an outlet carries out the temperature of the
last cell. Type and value are taken face by face. The surface of a solid is
isothermal if the solid has a `temperature`, and adiabatic otherwise.

---

## 7. Immersed solid obstacle (Square Cylinder only)

A solid is not a boundary of the domain: it is a block of P-cells flagged
`is_solid` inside the mesh, each with the `solid_id` of its `[[solid]]`. The
mesher puts a grid line on every edge, so the surface always coincides with cell
faces. There can be several solids. Each surface is a **no-slip, impermeable
wall**:

| Variable | Treatment | Where |
|---|---|---|
| $u$, $v$ on the surface (normal) | $0$; nodes with exactly one solid neighbour cell ([`uNodeOnObstacleSurface`](../../src/core/mesh/ObstacleMask.hpp)) | `applyBoundaryConditions` |
| $u$, $v$ inside the solid | held at $0$, never evaluated | `applyBoundaryConditions`, `advance` skips them |
| $u$, $v$ tangential | image ghost $\phi_{ghost} = -\phi_P$ (wall value 0) at distance $2h$ to the **facing** side of the solid (a solid neighbour to the east means the wall is its west face) | `uRHS`/`vRHS`, `DiffusionOperator` |
| $p$ | Neumann: `close_solid_interfaces` sets `bc_* = true` on both sides of the interface, so the Laplacian skips those faces; solid cells get an identity row ($p = 0$, decoupled) | `LaplaceOperator` ([line 27](../../src/core/operators/LaplaceOperator.cpp)) |
| $\nabla\cdot u^*$ | 0 in solid cells | [DivergenceOperator.cpp](../../src/core/operators/DivergenceOperator.cpp) |

The helpers deciding, at each stencil lookup, whether a neighbour is fluid,
on the surface, or inside the solid are in
[src/core/mesh/ObstacleMask.hpp](../../src/core/mesh/ObstacleMask.hpp). Without solids
all of these branches are inactive.

---

## 8. When the conditions are applied in a time step

```
for each step (Simulation::run):
    momentum.advance(u, v, dt)                 # predictor: interior nodes only
    addBuoyancy(...)                           # energy only, interior v* nodes
    momentum.applyBoundaryConditions(u*, v*)   # (1) BCs on u* BEFORE the PPE
    b = -(rho/dt) * div(u*) * V                # uses the boundary values set in (1)
    p = solve(A, b)
    projectVelocity(p, ...)                    # corrects interior nodes only
    momentum.applyBoundaryConditions(u, v)     # (2) BCs on u^{n+1}
    energy.advance(T, u, v, dt)                # energy only, temperature ghosts inside
```

- Call **(1)** ([Simulation.cpp](../../src/core/Simulation.cpp)) makes sure the
  divergence that drives the pressure equation sees the correct wall,
  inlet and outlet fluxes. Without it, the predictor's values on the
  obstacle surface leaked into the divergence of the neighbouring cells
  (a bug fixed during the cylinder validation, see
  [../reference/development_log.md](../reference/development_log.md)).
  For the cavities it changes nothing (the wall values are fixed).
- Call **(2)** ([Simulation.cpp](../../src/core/Simulation.cpp)) resets the
  boundary nodes after the projection. Outlets keep the velocity that the
  projection gave them.
- The tangential ghosts (§4) and temperature ghosts (§6) are not stored in
  the fields; they are evaluated inside the stencils every time.

---

## 9. Summary per scenario

| | West | East | South | North | Solid |
|---|---|---|---|---|---|
| **Lid-driven cavity** | `wall` | `wall` | `wall` | `wall`, `velocity = [1.0, 0.0]` | — |
| **Diff. heated cavity** | `wall`, `temperature = 1.0` | `wall`, `temperature = 0.0` | `wall` | `wall` | — |
| **Square cylinder** | `inlet`, uniform | `outlet` | `wall` | `wall` | no-slip |
| **Square cylinder, Breuer** | `inlet`, parabolic | `outlet` | `wall` | `wall` | no-slip |

The scenario pages give the same conditions in mathematical form, with a
sketch of the domain.

---

## 10. Limitations (what is not implemented)

| Limitation | Effect | Where to change it |
|---|---|---|
| Outlet pressure is always 0 | a convective outlet is not available | `LaplaceOperator` |
| Heat is not solved inside solids | surfaces are isothermal or adiabatic | `EnergySolver` |
| Solids are rectangles aligned with the mesh | no curved shapes | [geometry.py](../../python/nsflow/geometry.py) and the wall stencils |
