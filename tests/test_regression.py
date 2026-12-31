"""The generic solver must reproduce the results of the original one."""
import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
import pytest

from nsflow import mesh, run
from nsflow.case import load_case, parse_case

BASELINE = Path(__file__).parent / "regression" / "baseline"
needs_solver = pytest.mark.skipif(not run.SOLVER.exists(), reason="build nssolve first")


def field(path):
    text = path.read_text()
    return np.array(text[text.index("LOOKUP_TABLE default") + 20:].split(), float)


def launch(folder, m, settings):
    (folder / "mesh.json").write_text(json.dumps(m))
    (folder / "run.json").write_text(json.dumps(settings))
    subprocess.run([run.SOLVER, folder, folder / "out"], check=True, capture_output=True,
                   env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=170)
    return json.loads((folder / "out" / "summary.json").read_text())


@needs_solver
@pytest.mark.parametrize("path", sorted(BASELINE.glob("*.npz")), ids=lambda p: p.stem)
def test_same_results_as_original(path, tmp_path):
    ref = np.load(path)
    case = load_case(path.stem)
    p, value = case.physics, float(ref["value"])
    if p.energy:
        p.Ra = value
    else:
        p.Re, p.nu = value, p.velocity * p.length / value
    m = mesh.build(case)
    # Start from the very same faces: a last-digit difference could change an
    # iteration count and hide or fake a real change.
    m["x_faces"], m["y_faces"] = ref["x_faces"].tolist(), ref["y_faces"].tolist()
    case.time.dt, case.time.max_steps, case.time.t_end = float(ref["dt"]), int(ref["steps"]), None
    case.time.steady_tol = 0.0
    # Use the pressure solver and iteration cap of the original code.
    launch(tmp_path, m, {**run.config(case, m), "pressure_solver": "pcg" if case.solids else "cg"})
    for name in ("pressure", "u_velocity", "v_velocity", "temperature"):
        if name in ref:
            f = field(tmp_path / "out" / "fields" / f"{name}.vtk")
            scale = ref[name + "_stats"][1]
            assert np.abs(f[::int(ref["stride"])] - ref[name]).max() <= 1e-10 * scale, name
            assert np.abs(f).max() == pytest.approx(scale, rel=1e-10)


@needs_solver
@pytest.mark.parametrize("name", ["backward_step", "two_obstacles", "l_cavity"])
def test_new_geometries_run(name, tmp_path):
    case = load_case(name)
    case.mesh.level = "coarse"
    m = mesh.build(case)
    settings = {**run.config(case, m), "max_steps": 600, "steady_tol": 0.0}
    s = launch(tmp_path, m, settings)
    assert s["status"] == "finished"
    assert s["unconverged_pressure_solves"] == 0
    assert s["max_divergence"] < 1e-3
    solid = np.concatenate([np.full(n, v) for v, n in m["cell_solid_rle"]]).reshape(m["ny"], m["nx"]) > 0
    u = field(tmp_path / "out" / "fields" / "u_velocity.vtk").reshape(m["ny"], m["nx"] + 1)
    assert (u[:, 1:-1][solid[:, 1:] | solid[:, :-1]] == 0).all()     # no flow in or into solids
    assert np.abs(u).max() < 3 and math.isfinite(np.abs(u).sum())


@needs_solver
def test_default_pressure_solver_agrees_with_cg(tmp_path):
    case = load_case("l_cavity")
    case.mesh.level = "coarse"
    m = mesh.build(case)
    fields = {}
    for solver in ("mic", "pcg"):
        (tmp_path / solver).mkdir()
        launch(tmp_path / solver, m, {**run.config(case, m), "max_steps": 300, "steady_tol": 0.0,
                                      "pressure_solver": solver, "pressure_iteration_cap": 20000})
        fields[solver] = field(tmp_path / solver / "out" / "fields" / "u_velocity.vtk")
    assert np.abs(fields["mic"] - fields["pcg"]).max() < 1e-5


def test_unsupported_physics_is_refused():
    from test_mesh import data
    d = data(inlet=True)
    d["boundary"][2]["type"] = "symmetry"
    case = parse_case(d, Path("t.toml"))
    assert any("symmetry" in s for s in run.unsupported(case))
    d = data([((.4, .4), (.6, .6))])
    d["physics"] = {"equations": ["momentum", "energy"], "Ra": 1e3}
    assert run.unsupported(parse_case(d, Path("t.toml")))
