# The Staggered (MAC) Grid

Theory notes on the mesh: why it is staggered, how it is built, how
stretching/refinement works, and how boundary conditions attach to it. For
the equations being discretized, see [equations.md](equations.md); for how
the mesh is consumed by the solver classes, see [solver.md](solver.md).

---

## 1. Why a staggered grid?

- On a **collocated** grid (all variables at cell centers), the discrete
  pressure gradient and divergence operators have a null space of
  oscillatory "checkerboard" pressure modes — pressure can oscillate
  node-to-node without producing any force, so it is never damped
  (checkerboarding).
- The **Marker-and-Cell (MAC) staggered grid** avoids this by storing
  different variables at different locations within each cell:
  - **Pressure** $p$ (and, for the heated cavity, **temperature** $\theta$) at
    the cell **center**.
  - **$u$-velocity** at the vertical **east/west faces**.
  - **$v$-velocity** at the horizontal **north/south faces**.
- This placement is also the natural one for finite-volume fluxes: the face
  velocities ARE the normal velocities needed to compute the flux through
  that face — no interpolation required for the divergence or convective
  terms.

---

## 2. Three meshes, one geometry

The solver builds **three separate logical grids** from one set of face
coordinates, all sharing the same physical domain:

```cpp
GridData p = pressure_grid(x_faces, y_faces, depth);   // pressure / temperature
GridData u = u_grid(p, depth, original_positions);     // u-velocity
GridData v = v_grid(p, depth, original_positions);     // v-velocity
```
([Grid.hpp](../../src/core/mesh/Grid.hpp)). The face coordinates come from
`mesh.json`, written by the mesher.

| Grid | Lives at | Size (N×M pressure cells) | Role |
|---|---|---|---|
| `pMesh` | cell centers | $N \times M$ | pressure $p$, temperature $\theta$ |
| `uMesh` | vertical (east/west) faces | $(N{+}1) \times M$ | $u$-velocity |
| `vMesh` | horizontal (north/south) faces | $N \times (M{+}1)$ | $v$-velocity |

- **`u_grid`** shares the Y faces of the pressure grid and places U-cell
  boundaries at the **centres** of the P cells in X. U node $k$ sits exactly on
  the face between P cells $(k-1)$ and $k$, so no interpolation is needed to know
  where it lies relative to its neighbours. With `original_positions` it sits at
  the centre of its own cell, as in the original driver.
- **`v_grid`** is the symmetric analogue in Y.

### Indexing convention (used identically in every solver class)

1-based logical indices, mapped to 0-based flat storage, row-major
(j/l-major, i/k-minor):

```cpp
pIdx(i, j) = (j-1)*N_cells_x + (i-1)     // P cell  (i=1..N,   j=1..M)
uIdx(k, j) = (j-1)*N_cells_x + (k-1)     // U node  (k=1..N+1, j=1..M)
vIdx(i, l) = (l-1)*N_cells_x + (i-1)     // V node  (i=1..N,   l=1..M+1)
```

- Appears verbatim and consistently in
  [PressurePoissonSystem.hpp](../../src/core/PressurePoissonSystem.hpp),
  [MomentumSolver.hpp](../../src/core/MomentumSolver.hpp), and
  [EnergySolver.hpp](../../src/core/EnergySolver.hpp) — this shared convention is
  what lets all the solver pieces address the same physical location
  consistently without passing coordinates around.
- Staggered face mapping for a P cell $(i,j)$:
  - East face $\leftrightarrow$ U node $k = i+1$; West face $\leftrightarrow$ U node $k=i$.
  - North face $\leftrightarrow$ V node $l = j+1$; South face $\leftrightarrow$ V node $l=j$.

---

## 3. Geometric data stored per cell

`pressure_grid` computes and stores, for every cell
([Grid.cpp](../../src/core/mesh/Grid.cpp)):

- `xvc[i]`, `yvc[j]` — **face** coordinates (cell boundaries).
- `x[i]`, `y[j]` — cell **centroids**, including one layer of **ghost
  cells** (index 0 and N+1 / M+1) mirrored just outside the domain, used by
  the ghost-cell image method (see [boundary_conditions.md §4](boundary_conditions.md#4-velocity-tangential-component-ghost-cell-image-method)).
- `Se, Sw, Sn, Ss` — face **areas** (`Δy·depth` for E/W faces, `Δx·depth`
  for N/S faces) — the depth `depth` makes a "2D" simulation a true 3D
  finite-volume problem with one cell in the third direction.
- `V` — cell **volume** (`Δx·Δy·depth`).

These fields are **the contract** between the mesh and every operator/solver:
`DiffusionOperator`, `GradientOperator`, `DivergenceOperator`,
`LaplaceOperator`, `EnergySolver` all read centroids and face areas directly
from `GridData` rather than recomputing geometry themselves.

---

## 4. Mesh stretching (refinement)

By default (`mode = "auto"`) the mesher sizes the cells from the physics and lets
them grow away from every wall: see [../meshing.md](../meshing.md#mesh-settings).
A hand-tuned grid (`mode = "zones"`) uses a `sinh`-based mapping in each zone, in
[zones.py](../../python/nsflow/meshing/zones.py):

- **Uniform case:** if $|\beta| < 10^{-6}$, cells are evenly spaced,
  $\Delta x = L/N$.
- **Refine at the end** ($x=L$) if $\beta > 0$.
- **Refine at the start** ($x=0$) if $\beta < 0$.
- **Algorithm**, for `num_cells` cells over `[0, length]`:
  1. Generate a uniform logical coordinate $\xi_i \in [-1, 1]$.
  2. Shift and evaluate a $\sinh$ function centered on the focus point,
     then re-normalize it back to $[-1, 1]$:
     $$
     g(\xi) = \frac{\sinh(\beta(\xi - \xi_{focus})) - v_{min}}{v_{max}-v_{min}}
     \cdot 2 - 1
     $$
  3. Map the normalized coordinate to physical space:
     $x = \tfrac{L}{2}(1 + g(\xi)) + \text{offset}$.
- Larger $|\beta|$ concentrates more cells near the focus point. In the
  differentially heated cavity this lets the mesh resolve the thin thermal
  boundary layers at the hot/cold walls, where the Nusselt number is measured.
- Each value of `beta` controls **one zone** (§5) and refines towards **one end**
  of that zone only, chosen by its sign.

> **The two cavity cases refine towards one corner only.** They use a single zone
> per direction with $\beta = +0.8$, so the 120×120 grid is refined towards
> $x = L$ and $y = H$: $h = 0.0144$ at the west and south walls, and $h = 0.0056$
> at the east wall and under the lid. Refining both walls needs a second zone or
> `mode = "auto"`.

> **Accuracy on stretched grids.** On its own, the `LaplaceOperator` stencil
> `a_E = Se / (x[i+1] - x[i])` has a first-order truncation error on a
> non-uniform mesh (rate ≈ 1.0 in "Suite 10" of
> [operators_verification.md](../reference/operators_verification.md)). The computed
> flow does not lose its order. A grid study of the lid-driven cavity at
> $Re = 100$ with $\beta = 0.8$ (27², 40², 60² cells) gives observed orders of
> 1.9 to 2.5 for the kinetic energy and the mid-plane extrema.
>
> **Do not replace the coefficient with `2/(h_e+h_w)`.** The present stencil is
> exactly the discrete divergence of the discrete gradient. That identity is what
> makes the projected velocity divergence-free; changing only the Laplacian
> would break it.

---

## 5. Zones: the domain is split into regions

With `mode = "zones"` each direction is split at the positions given in `edges`.
Zone $k$ has `cells[k]` cells and stretching `beta[k]`, and there can be any
number of them:

```toml
x = { edges = [0.0, 1.5, 1.625, 6.25], cells = [52, 16, 140], beta = [1.6, 0.0, -1.7] }
```

Every edge of a solid, and every division between boundaries, must be a grid
line. In the cylinder cases the centre zone is exactly the solid, which also
concentrates cells around it. Zones only set the cell density: the cells inside a
solid are flagged separately, from the `[[solid]]` entries.

---

## 6. Connectivity and boundary definition

- `pressure_grid` gives every cell its East/West/North/South neighbour id, or
  `-1` with a boundary flag at a domain edge. `close_solid_interfaces` sets the
  same flags at every fluid/solid interface.
- `load_case` fills `bound_west/east/north/south` (velocity) and `bound_*_T`
  (temperature), one `BoundaryFace` per face. See
  [boundary_conditions.md](boundary_conditions.md).

---

## 7. VTK export (for ParaView)

- `Simulation::write` ([Simulation.cpp](../../src/core/Simulation.cpp)) writes a
  **rectilinear grid** VTK file (`DATASET RECTILINEAR_GRID`) per field, with one
  scalar per cell (`CELL_DATA` / `SCALARS` / `LOOKUP_TABLE`).
- Because the grid is rectilinear (not a general unstructured mesh), only
  the 1D face coordinate arrays (`X_COORDINATES`, `Y_COORDINATES`) need to be
  written — ParaView reconstructs the full 2D grid from the tensor product.
- Files and folders: [../outputs.md](../outputs.md).
