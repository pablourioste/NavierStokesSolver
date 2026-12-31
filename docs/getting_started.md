# Getting Started — Build, Run, Plot

Every command is run from the **repository root**.

## 1. Requirements

- CMake ≥ 3.15 and a C++17 compiler (g++ or clang++).
- Python ≥ 3.11 with the packages in [requirements.txt](../requirements.txt).
  LaTeX is optional: without it the figures use matplotlib's own fonts.

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

`./ns` uses `.venv` by itself.

## 2. Build

```bash
./ns build      # once, and after changing src/
```

It compiles two programs into `build/`: `nssolve`, the solver that `ns` calls,
and `operator_verify`, the checks of the discrete operators.

## 3. First case

```bash
./ns new demo       # copies a case to cases/demo/case.toml
./ns run demo       # mesh, solve, draw
```

Results go to `runs/demo/<level>/results/` ([outputs.md](outputs.md)). To see the
case, change its geometry, run it and look at the results in the browser:

```bash
./ns view demo
```

Everything a case can contain is in [meshing.md](meshing.md). These are ready to
run; `./ns new my_case --template NAME` copies one of them:

| Case | Shows |
|---|---|
| `vortex_street` | a flow that never gets steady; what `./ns view` opens |
| `lid_driven_cavity` | a moving wall; validated against Ghia et al. |
| `differentially_heated_cavity` | energy equation and buoyancy; validated against de Vahl Davis |
| `square_cylinder_breuer` | a solid in a channel, forces; validated against Breuer et al. |
| `square_cylinder` | the same with uniform inflow |
| `backward_step`, `l_cavity`, `two_obstacles` | other shapes made with rectangles |

## 4. Validated results

The results behind the validation tables are in `output/`. The original driver
of this repository computed them (git tag `original-driver`), and `nssolve`
reproduces that driver. These scripts redraw their figures and tables:

```bash
.venv/bin/python plotters/plot_results.py                                  # lid-driven cavity
.venv/bin/python plotters/plot_dhc.py                                      # heated cavity
.venv/bin/python plotters/plot_square_cylinder.py square_cylinder_breuer   # cylinder
build/operator_verify && .venv/bin/python plotters/plot_convergence.py     # operators
```

## 5. Tests

```bash
.venv/bin/python -m pytest -q -n 6 tests
```

## 6. Troubleshooting

| Symptom | What to do |
|---|---|
| `the solution diverged; reduce dt` | set `dt = "auto"`, or a smaller value: the limit is about $h_{\min}^2/(8\nu)$ ([theory/equations.md §6](theory/equations.md#6-stability-of-the-explicit-scheme)) |
| the mesh report has errors | each one says what to change; `--ignore-quality` runs anyway |
| the run is too slow | `--level coarse`; `ns solve CASE --estimate` tells the time before starting |
| the run never stops early | set `steady_tol` in `[time]`; periodic flows never get steady |
| `results` already exist | `--force` replaces them |
