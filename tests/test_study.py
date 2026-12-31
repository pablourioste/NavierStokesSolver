"""Grid study: order, uncertainty and similarity of the grids."""
import json
from pathlib import Path

import numpy as np
import pytest

from nsflow import geometry, mesh, study
from nsflow.case import CASES_DIR, load_case
from test_mesh import make
from test_regression import needs_solver

CASES = sorted(p.parent.name for p in CASES_DIR.glob("*/case.toml"))


@pytest.mark.parametrize("p", [1.0, 1.7, 2.0])
def test_known_order_is_recovered(p):
    h = [0.093, 0.06, 0.041]                              # unequal ratios on purpose
    q = study.analyse([3.0 + 5.0 * a ** p for a in h], h)
    assert q["verdict"] == "converging"
    assert q["order"] == pytest.approx(p, abs=1e-6)
    assert q["extrapolated"] == pytest.approx(3.0, abs=1e-6)
    f1 = 3.0 + 5.0 * h[2] ** p
    assert q["gci"] == pytest.approx(1.25 * (f1 - 3.0) / f1, rel=1e-5)


def test_order_above_two_does_not_shrink_the_uncertainty():
    h = [0.09, 0.06, 0.04]
    q = study.analyse([1.0 + a ** 4 for a in h], h)
    f = q["values"]
    assert q["order"] == pytest.approx(4.0, abs=1e-6)
    assert q["gci"] == pytest.approx(1.25 * abs(f[1] - f[2]) / f[2] / (1.5 ** 2 - 1))


@pytest.mark.parametrize("f,verdict", [((1, 2, 1.5), "oscillating"), ((1, 1.1, 1.5), "diverging"),
                                       ((1, 1, 1), "same"), ((1e-9, -1e-8, 2e-9), "zero"),
                                       ((1, 2, 2), "oscillating")])
def test_no_order_is_claimed_without_convergence(f, verdict):
    q = study.analyse(list(map(float, f)), [0.09, 0.06, 0.04])
    assert q["verdict"] == verdict and q["gci"] is None


@pytest.mark.parametrize("name", CASES)
def test_grids_are_similar(name):
    case = load_case(name)
    g = study.grids(case)
    assert g[1] == mesh.build(case)
    for m in g:
        for a, k in enumerate(("x_faces", "y_faces")):
            f = np.array(m[k])
            assert (np.diff(f) > 0).all() and set(geometry.lines(case, a)) <= set(m[k])
    for a, k in enumerate(("nx", "ny")):
        assert g[2][k] / g[1][k] == pytest.approx(1.5, rel=0.05)
        assert g[1][k] / g[0][k] == pytest.approx(1.5, rel=0.05)


@needs_solver
def test_study_of_a_cavity(tmp_path):
    """Ghia et al. (1982), Re = 100: u_min = -0.21090, v_max = 0.17527, v_min = -0.24533."""
    case = make(Re=100.0, mode="auto", level="coarse")
    next(b for b in case.boundaries if b.side == "north").velocity = (1.0, 0.0)
    case.path = tmp_path / "case.toml"
    case.path.write_text("")
    case.time.t_end, case.time.steady_tol, case.monitors = 60.0, 1e-4, ["centerlines"]
    out = study.study(case, tmp_path / "study")
    q = out["quantities"]
    assert json.loads((tmp_path / "study" / "study.json").read_text()) == out
    assert all(g["status"] == "steady" for g in out["grids"])
    assert "u_max mid-plane" not in q                     # it sits on the lid
    for name, ghia in (("u_min", -0.21090), ("v_max", 0.17527), ("v_min", -0.24533)):
        r = q[f"{name} mid-plane"]
        assert 1.7 < r["order"] < 2.4
        assert r["extrapolated"] == pytest.approx(ghia, rel=0.04)
        # The uncertainty announced covers the distance to the extrapolated value.
        assert abs(r["values"][2] - r["extrapolated"]) <= r["gci"] * abs(r["values"][2])
    with pytest.raises(study.CaseError):
        study.study(case, tmp_path / "study")
