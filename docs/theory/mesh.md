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
GridData pMesh = myConfig.generate_mesh();        // pressure / temperature
GridData uMesh = myConfig.generate_u_mesh(pMesh);  // u-velocity
GridData vMesh = myConfig.generate_v_mesh(pMesh);  // v-velocity
```
([src/main.cpp:153-155](../../src/main.cpp#L153-L155))

| Grid | Lives at | Size (N×M pressure cells) | Role |
|---|---|---|---|
| `pMesh` | cell centers | $N \times M$ | pressure $p$, temperature $\theta$ |
| `uMesh` | vertical (east/west) faces | $(N{+}1) \times M$ | $u$-velocity |
| `vMesh` | horizontal (north/south) faces | $N \times (M{+}1)$ | $v$-velocity |

- **`uMesh` construction**
  ([src/mesh/MeshGenerator.cpp:333-389](../../src/mesh/MeshGenerator.cpp#L333-L389)):
  shares `pMesh`'s Y faces exactly, and places U-cell boundaries at the
  **centers** of the P cells in X — so U node $k$ sits exactly on the shared
  face between P cells $(k-1)$ and $k$. This is what makes the staggering
  exact and consistent: no extra interpolation is needed to know where a U
  node lies relative to its neighboring P cells.
- **`vMesh` construction** is the symmetric analogue in Y
  ([src/mesh/MeshGenerator.cpp:391+](../../src/mesh/MeshGenerator.cpp#L391)).

### Indexing convention (used identically in every solver class)

1-based logical indices, mapped to 0-based flat storage, row-major
(j/l-major, i/k-minor):

```cpp
pIdx(i, j) = (j-1)*N_cells_x + (i-1)     // P cell  (i=1..N,   j=1..M)
uIdx(k, j) = (j-1)*N_cells_x + (k-1)     // U node  (k=1..N+1, j=1..M)
vIdx(i, l) = (l-1)*N_cells_x + (i-1)     // V node  (i=1..N,   l=1..M+1)
```

- Appears verbatim and consistently in
  [PressurePoissonSystem.hpp](../../src/PressurePoissonSystem.hpp),
  [MomentumSolver.hpp](../../src/MomentumSolver.hpp), and
  [EnergySolver.hpp](../../src/EnergySolver.hpp) — this shared convention is
  what lets all the solver pieces address the same physical location
  consistently without passing coordinates around.
- Staggered face mapping for a P cell $(i,j)$:
  - East face $\leftrightarrow$ U node $k = i+1$; West face $\leftrightarrow$ U node $k=i$.
  - North face $\leftrightarrow$ V node $l = j+1$; South face $\leftrightarrow$ V node $l=j$.

---

## 3. Geometric data stored per cell

`generate_mesh()` computes and stores, for every cell
([src/mesh/MeshGenerator.cpp:152-260](../../src/mesh/MeshGenerator.cpp#L152-L260)):

- `xvc[i]`, `yvc[j]` — **face** coordinates (cell boundaries).
- `x[i]`, `y[j]` — cell **centroids**, including one layer of **ghost
  cells** (index 0 and N+1 / M+1) mirrored just outside the domain, used by
  the ghost-cell image method (see [boundary_conditions.md §4](boundary_conditions.md#4-velocity-tangential-component-ghost-cell-image-method)).
- `Se, Sw, Sn, Ss` — face **areas** (`Δy·W_depth` for E/W faces, `Δx·W_depth`
  for N/S faces) — the depth `W_depth` makes a "2D" simulation a true 3D
  finite-volume problem with one cell in the third direction.
- `V` — cell **volume** (`Δx·Δy·W_depth`).

These fields are **the contract** between the mesh and every operator/solver:
`DiffusionOperator`, `GradientOperator`, `DivergenceOperator`,
`LaplaceOperator`, `EnergySolver` all read centroids and face areas directly
from `GridData` rather than recomputing geometry themselves.

---

## 4. Mesh stretching (refinement)

Refinement towards walls (where gradients/boundary layers are steepest) is
done with a `sinh`-based mapping in
[`generate_stretched_coords`](../../src/mesh/MeshGenerator.cpp#L79):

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
- Each of `beta_x_west`, `beta_x_center`, `beta_x_east`, `beta_y_south`,
  `beta_y_center`, `beta_y_north` (`input/<scenario>/stretch.txt`) controls
  the stretching of **one zone** (§5), and refines towards **one end** of
  that zone only (the end chosen by the sign of $\beta$).

> **Single-zone cavities refine towards one corner only.** The two cavity
> scenarios use a single zone (west in $x$, south in $y$), so only
> `beta_x_west` and `beta_y_south` act; `beta_x_east`/`beta_y_north` have no
> effect because those zones have no cells. With the shipped
> $\beta = +0.8$ the 120×120 grid is refined towards $x = L$ and $y = H$
> only: cell size goes from $h = 0.0144$ at the west/south walls to
> $h = 0.0056$ at the east wall and under the lid. Refining both walls of a
> cavity would need a second zone (see §5).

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

## 5. Zones: the domain is split into a 3×3 grid of regions

- The domain is partitioned in X into **west / center / east** zones and in Y
  into **south / center / north** zones, each stretched independently and
  then merged into one set of global face coordinates
  ([src/mesh/MeshGenerator.cpp:191-237](../../src/mesh/MeshGenerator.cpp#L191-L237)).
- Zone extents and their input keys:

  | Direction | Zone | Extent | Cells | Stretching |
  |---|---|---|---|---|
  | $x$ | west | $[0,\ x_{NW}]$ | `N_cells_west` | `beta_x_west` |
  | $x$ | center | $[x_{NW},\ x_{NE}]$ | `N_cells_center` | `beta_x_center` |
  | $x$ | east | $[x_{NE},\ L]$ | `N_cells_east` | `beta_x_east` |
  | $y$ | south | $[0,\ y_{SW}]$ | **`M_cells_west`** | `beta_y_south` |
  | $y$ | center | $[y_{SW},\ y_{NW}]$ | `M_cells_center` | `beta_y_center` |
  | $y$ | north | $[y_{NW},\ H]$ | **`M_cells_east`** | `beta_y_north` |

  Note the naming: the $y$ cell counts reuse the `west/center/east` suffixes,
  so `M_cells_west` is the **south** zone and `M_cells_east` the **north**
  zone. `node_SE` is read but not used by the generator.
- Zone boundaries are set by four corner nodes in
  `input/<scenario>/data.txt` (e.g. [the lid-driven cavity's](../../input/lid_driven_cavity/data.txt)): `node_NW`, `node_NE`, `node_SW`,
  `node_SE`.
- **For the two closed-cavity scenarios** (lid-driven cavity, differentially
  heated cavity), the corner nodes are placed at the domain corners and
  `center`/`east` zone cell counts are set to 0 in `stretch.txt`, which
  collapses the partition to a **single** west/south block covering the whole
  domain — i.e. a plain rectangular cavity, just built through a more general
  3-zone machinery.
- **For the Square Cylinder scenario**, the corner nodes are placed so the
  **center zone in both X and Y exactly matches the solid obstacle
  footprint** — this is purely a mesh-density choice (concentrating cells
  around the obstacle via `beta_x_center`/`beta_y_center`). The actual
  fluid/solid masking is a separate mechanism:
  `MeshConfig::mark_solid_block()` flags P-cells by centroid position
  *after* the mesh and connectivity already exist (see
  [solver.md](solver.md) and
  [../scenarios/square_cylinder.md](../scenarios/square_cylinder.md)) — the
  zone system only shapes mesh density, it does not by itself remove cells
  from the fluid domain.

---

## 6. Connectivity and boundary definition

- [`build_connectivity`](../../src/mesh/MeshGenerator.cpp#L448) builds, for
  every cell, its East/West/North/South neighbor id (or `-1` with a boundary
  flag set if the cell touches a domain edge). Used mainly for inspection
  and future general-stencil needs; the production solvers address
  neighbors directly via the `pIdx`/`uIdx`/`vIdx` formulas in §2 rather than
  walking this table.
- [`define_boundaries`](../../src/mesh/MeshGenerator.cpp#L996) reads
  `input/<scenario>/boundaries.txt` (e.g. [the lid-driven cavity's](../../input/lid_driven_cavity/boundaries.txt)) and populates
  `mesh.bound_west/east/north/south` — one `BoundaryFace` entry per boundary
  cell on that side, carrying a `BCType` and a prescribed value.
  - File format: `BOCO_NAME  FACE  IDX_START  IDX_END  TYPE  VALUE`, where
    the index range is **half-open** `[start, end)` — `0 9999` covers an
    entire side regardless of mesh resolution.
- [`define_temperature_boundaries`](../../src/mesh/MeshGenerator.cpp#L1086)
  does the same for temperature, reading
  [input/differentially_heated_cavity/boundaries_T.txt](../../input/differentially_heated_cavity/boundaries_T.txt) into the parallel
  `bound_*_T` lists. It **copies geometry** (position, area) from the
  velocity boundary lists and only overwrites type/value — faces not
  mentioned default to adiabatic (`WALL_ADIABATIC`).
- **`BCType`** enum
  ([src/mesh/Mesh_config.h:25-33](../../src/mesh/Mesh_config.h#L25-L33)):
  `WALL_ADIABATIC`, `WALL_FIXED_VALUE`, `INLET`, `OUTLET`, `SYMMETRY`,
  `WALL_ISOTHERMAL`, `UNDEFINED`. Velocity BCs mainly use `WALL_FIXED_VALUE`
  (e.g. the moving lid) and plain `WALL` (no-slip, value 0); temperature BCs
  use `WALL_ISOTHERMAL` (Dirichlet $\theta$) and `WALL_ADIABATIC` (zero flux).

---

## 7. VTK export (for ParaView)

- `export_mesh_to_VTK` and the field-writer in
  [src/main.cpp](../../src/main.cpp) write a **rectilinear grid** VTK file
  (`DATASET RECTILINEAR_GRID`) with one scalar per cell
  (`CELL_DATA` / `SCALARS` / `LOOKUP_TABLE`).
- Because the grid is rectilinear (not a general unstructured mesh), only
  the 1D face coordinate arrays (`X_COORDINATES`, `Y_COORDINATES`) need to be
  written — ParaView reconstructs the full 2D grid from the tensor product.
- Outputs per case land in `output/<scenario>/Re_<value>/fields/` or
  `output/<scenario>/Ra_<value>/fields/`: `pressure.vtk`, `u_velocity.vtk`,
  `v_velocity.vtk`, and (DHC only) `temperature.vtk`. The meshes go to
  `output/<scenario>/mesh/`.

## Position of the velocity nodes

Velocities live on the faces of the pressure cells. The original meshes store
each node at the centre of its own control volume instead. That puts the
normal-velocity node of a wall a quarter of a cell inside the fluid, and shifts
interior nodes slightly where the cell size changes, which alters the
diffusion and convection distances. `nssolve` places the nodes on the faces;
`mesh_gen` keeps the original positions. Measured effect: mean Nusselt number of
the heated cavity ($Ra = 10^4$, $40^2$) 2.2925 to 2.2926; Breuer cylinder at
$Re = 40$, $C_D$ 1.7155 to 1.7158 and $L_r/D$ 2.1434 to 2.1449.
