# Code Map — Which File Does What

For the order in which these pieces run in a time step see
[../theory/solver.md §0](../theory/solver.md#0-overview-the-per-timestep-pipeline).

```
case.toml ──nsflow──> mesh.json + run.json ──nssolve──> fields, data, summary.json ──nsflow──> figures
```

Python decides everything about the case. The C++ program only reads two files
and advances the flow; it knows no case by name.

## 1. Solver — `src/`

| File | Role |
|---|---|
| [app/main.cpp](../../src/app/main.cpp) | `nssolve RUN_DIR OUT_DIR`: load, run, write; Ctrl+C stops and still writes |
| [core/CaseSetup.cpp](../../src/core/CaseSetup.cpp) | `load_case`: reads and checks `mesh.json` and `run.json`, builds the grids and boundary faces |
| [core/Simulation.cpp](../../src/core/Simulation.cpp) | the time loop, the stop test, saved frames, fields and `summary.json` |
| [core/MomentumSolver.cpp](../../src/core/MomentumSolver.cpp) | predictor (AB2, central or upwind convection), velocity boundary conditions |
| [core/PressurePoissonSystem.cpp](../../src/core/PressurePoissonSystem.cpp) | pressure matrix, right-hand side, projection |
| [core/EnergySolver.cpp](../../src/core/EnergySolver.cpp) | temperature transport |
| [core/Buoyancy.hpp](../../src/core/Buoyancy.hpp) | Boussinesq force on the predictor |
| [core/mesh/Grid.hpp](../../src/core/mesh/Grid.hpp) | `GridData`, `BoundaryFace`; the pressure, $u$ and $v$ grids |
| [core/mesh/WallGhost.hpp](../../src/core/mesh/WallGhost.hpp) | tangential velocity at each face of a side |
| [core/mesh/ObstacleMask.hpp](../../src/core/mesh/ObstacleMask.hpp) | is a node inside a solid or on its surface |
| [core/operators/](../../src/core/operators/) | Laplacian, gradient, divergence, diffusion ([operators_verification.md](operators_verification.md)) |
| [core/linear/MicPcg.cpp](../../src/core/linear/MicPcg.cpp) | the pressure solver |
| [core/linear/Solvers.cpp](../../src/core/linear/Solvers.cpp) | sparse matrix; CG and Jacobi-PCG of the original driver, used by the regression tests |
| [monitors/Monitor.cpp](../../src/monitors/Monitor.cpp) | `forces`, `strouhal`, `centerlines`, `nusselt`; new ones go here |
| [monitors/ObstacleForces.cpp](../../src/monitors/ObstacleForces.cpp) | pressure and shear on a solid, shedding frequency |
| [verification/verify_operators.cpp](../../src/verification/verify_operators.cpp) | `operator_verify`: 10 suites with manufactured solutions |

## 2. The `ns` command — `python/nsflow/`

| File | Role |
|---|---|
| [cli.py](../../python/nsflow/cli.py) | the commands |
| [case.py](../../python/nsflow/case.py) | reads and checks `case.toml` |
| [geometry.py](../../python/nsflow/geometry.py) | geometry checks: overlaps, uncovered sides, isolated fluid |
| [advisor.py](../../python/nsflow/advisor.py) | cell sizes and time step from the physics |
| [meshing/auto.py](../../python/nsflow/meshing/auto.py), [zones.py](../../python/nsflow/meshing/zones.py) | automatic and hand-tuned meshes |
| [quality.py](../../python/nsflow/quality.py) | the mesh report |
| [mesh.py](../../python/nsflow/mesh.py) | builds and saves `mesh.json` |
| [run.py](../../python/nsflow/run.py) | writes `run.json`, starts `nssolve`, estimates times |
| [post.py](../../python/nsflow/post.py) | figures of a run, and `ns animate` |
| [fields.py](../../python/nsflow/fields.py), [staggered.py](../../python/nsflow/staggered.py) | read results: speed, vorticity, stream function, forces, frames |
| [study.py](../../python/nsflow/study.py) | three grids, observed order, GCI |
| [viewer/](../../python/nsflow/viewer/) | `ns view`: what it can do (`app.py`), edits of `case.toml` (`edits.py`), background runs (`job.py`), results for the page (`results.py`), local server (`server.py`) and page |

## 3. Browser version — `web/`

`web/build.py` puts it in `web/dist/`; the *Online version* workflow tests it and
publishes it. The page and the Python code are those of `ns view`.

| File | Role |
|---|---|
| [page.js](../../web/page.js) | sends the page's requests to a worker instead of a server |
| [python_worker.js](../../web/python_worker.js), [browser.py](../../web/browser.py) | `nsflow` on Pyodide |
| [solver_worker.js](../../web/solver_worker.js), [solver.cpp](../../web/solver.cpp) | the C++ core as WebAssembly, run in slices of 0.25 s |
| [check.py](../../web/check.py) | tries it in a real browser and compares it with `nssolve` |

## 4. The rest

| Path | Role |
|---|---|
| [cases/](../../cases/) | one folder per case |
| `runs/` | meshes and results of `ns`, ignored by git |
| `output/` | stored validation results of the original driver |
| [plotters/](../../plotters/) | figures and tables of `output/`; `nsplot.py` holds the shared style |
| [tests/](../../tests/) | pytest suite; `regression/baseline/` holds reference fields of the original driver |
| [docs/legacy/](../legacy/) | pages about the original driver and early prototypes, not built |
