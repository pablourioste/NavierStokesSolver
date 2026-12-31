# Cases, meshes and runs

A case is one file, `cases/<name>/case.toml`. The `ns` command turns it into
a mesh with a quality report, runs the solver on it and draws the results.

```bash
.venv/bin/pip install -r requirements.txt   # once
bash run.sh build                           # once, builds build/nssolve
./ns new my_case                            # copy a case as a starting point
./ns check my_case                          # validate it without meshing
./ns view my_case                           # see it, tune the mesh, save
./ns run my_case                            # mesh, solve and draw in one go

./ns mesh my_case --level fine              # or step by step
./ns solve my_case --level fine --estimate  # how long will it take?
./ns solve my_case --level fine
./ns post my_case --level fine
```

`ns new` copies `square_cylinder`; use `--template` to start from another
case. A case can also be given as a path. Results go to
`runs/<case>/<level>/`: `mesh.json`, `mesh_report.json` and a copy of the case.
`ns mesh` exits with 1 if the report has errors and 2 if the case is invalid.
`ns run` stops if the mesh report has errors; `--ignore-quality` overrides it.

## Results

`ns solve` writes to `runs/<case>/<level>/results/`, with a copy of the exact
inputs: `fields/` (VTK), `data/` (forces, profiles), `figures/` and
`summary.json` (status, change rate, divergence, monitor values). It refuses to
replace earlier results without `--force`, and old results stay in place until
the new run completes. Ctrl+C stops the run and still writes what it has.

The run ends at `t_end` or `max_steps`, or earlier once the change rate
$\max|\Delta u|/\Delta t$ (of the velocity, and of the temperature if solved) falls below `steady_tol`. `[output] monitors` accepts
`forces:<solid>`, `strouhal`, `centerlines` and `nusselt`.

`nusselt` gives the average $Nu = q\,L/(k\,\Delta T)$, with $\Delta T = 1$, for
every fixed-temperature wall (`Nu_<boundary>`) and solid (`Nu_solid_<solid>`),
positive when heat enters the fluid.

## Drawing the geometry

In the viewer, **Draw rectangle** adds a solid by dragging. Select one to move
it, pull its handles or type its exact position and size. Positions snap to the
`Snap` step and to nearby edges; set the step to 0 to switch it off. Arrow keys
move the selected solid one step, Delete removes it and Ctrl+Z undoes. **Save**
writes the solids to `case.toml`; nothing changes on disk before that.

## Editing the boundaries

Click a side of the domain, or its name in the panel, to select its boundary.
The panel then edits its type, speeds, profile, temperature and extent. Inlet
speed is given into the domain, so its sign never depends on the side.

- **Split in two**, or a double click on the side, divides a boundary. Drag the
  round handle, or type `From` and `To`, to place the division; the neighbour
  follows.
- **Remove part**, or Delete, gives its stretch to the neighbour.
- A boundary that ends at a solid follows it when the solid moves. If a stretch
  is left without a condition, the panel offers to add a wall there.
- Temperatures appear only when the case solves the energy equation.

A hand-tuned grid (`mode = "zones"`) is kept while only the conditions change;
moving a division or a solid switches it to an automatic mesh.

## Geometry

The fluid is the rectangle `[domain] size` minus every `[[solid]]`. Solids are
axis-aligned rectangles that may touch but not overlap. Steps, L shapes and
constrictions are made by placing solids against the domain sides. `circle`
and `polygon` are reserved names and are rejected today.

Every part of a side that touches fluid needs exactly one `[[boundary]]`:

| Entry | Meaning |
|---|---|
| `side` | `west`, `east`, `south` or `north` |
| `range` | optional `[from, to]` along the side, in physical coordinates |
| `type` | `wall`, `inlet`, `outlet` or `symmetry` |
| `velocity` | inlet velocity, or tangential velocity of a moving wall |
| `profile` | `uniform`, or `parabolic` over the open part with `velocity` as its peak |
| `temperature` | fixed temperature of a wall, or of the fluid at an inlet; leave it out for an adiabatic wall |

All types work on all four sides, and each side can be split into several
entries. What each one imposes:

| Type | Normal velocity | Tangential velocity | Pressure | Temperature |
|---|---|---|---|---|
| `wall` | 0 | `velocity` | zero gradient | `temperature` or adiabatic |
| `inlet` | `velocity` | `velocity` | zero gradient | `temperature` (required with energy) |
| `outlet` | set by the pressure, so mass is conserved | zero gradient | 0 | zero gradient |
| `symmetry` | 0 | zero gradient | zero gradient | adiabatic |

A `[[solid]]` also takes `temperature`; without it, its surface is adiabatic.
Heat is not solved inside solids.

`[physics]` takes `Re`, `length` and `velocity`. With
`equations = ["momentum", "energy"]` it also takes `Pr` (0.71 by default) and:

| Given | Problem | Scaling |
|---|---|---|
| `Ra` | natural convection | diffusivity 1, viscosity `Pr`; velocities in units of $\alpha/L$ when $L = 1$ |
| `Re` | forced convection, no buoyancy | viscosity `velocity * length / Re`, diffusivity viscosity / `Pr` |
| `Re` and `Ra` | mixed convection | as forced, with buoyancy $Ra\,\nu\alpha/L^3$ per unit temperature |

`Ra` is based on a temperature difference of 1, and gravity points to the south
side. With an inlet, buoyancy is measured from the temperature of the first inlet.

## Mesh settings

| Entry in `[mesh]` | Default | Meaning |
|---|---|---|
| `mode` | `auto` | `zones` keeps a hand-tuned grid (`x`, `y` with `edges`, `cells`, `beta`) |
| `level` | `medium` | `coarse`, `medium` or `fine` |
| `growth` | 1.1 | size ratio between neighbouring cells |
| `cells_gap` | 10 / 16 / 24 | minimum cells across each passage and each solid |
| `h_wall`, `h_max` | from the physics | cell size at walls and upper limit |
| `[[mesh.refine]]` | none | box with `min`, `max` and a cell size `h` |

The mesher places a grid line on every edge, so geometry is never moved. Wall
cells follow the boundary-layer scale, $L/\sqrt{Re}$ or $H\,Ra^{-1/4}$, with
2, 3 or 4.5 cells across it depending on the level. Cells then grow away from
the wall. Neighbouring cells never differ by more than 20 %.

The grid is Cartesian: refining one wall refines its whole row or column. The
report shows how many cells that costs.

**These sizes are estimates, not proof of grid independence.** They were
calibrated on the validated grids of this repository. Compare levels before
trusting a result.

## Tests

```bash
.venv/bin/python -m pytest -q -n 6 tests
```
