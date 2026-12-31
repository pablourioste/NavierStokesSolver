"""Case validation, meshing and mesh storage."""
import json
import random
import tomllib
from pathlib import Path

import numpy as np
import pytest

from nsflow import geometry, mesh
from nsflow.case import CASES_DIR, CaseError, load_case, parse_case

BASELINE = Path(__file__).parent / "regression" / "baseline"
CASES = sorted(p.parent.name for p in CASES_DIR.glob("*/case.toml"))


def data(solids=(), size=(1.0, 1.0), Re=100.0, inlet=False, **mesh_settings):
    sides = {s: {"name": s, "side": s, "type": "wall"} for s in ("west", "east", "south", "north")}
    if inlet:
        sides["west"].update(type="inlet", velocity=[1.0, 0.0])
        sides["east"].update(type="outlet")
    return {"domain": {"size": list(size)}, "boundary": list(sides.values()),
            "solid": [{"name": f"s{k}", "min": list(a), "max": list(b)}
                      for k, (a, b) in enumerate(solids)],
            "physics": {"Re": Re, "length": min(size)}, "mesh": mesh_settings}


def make(*a, **k):
    return parse_case(data(*a, **k), Path("test.toml"))


def verify(case, m):
    """The guarantees of the automatic mesher."""
    x, y = np.array(m["x_faces"]), np.array(m["y_faces"])
    for axis, f in enumerate((x, y)):
        w = np.diff(f)
        assert (w > 0).all()
        assert f[0] == 0.0 and f[-1] == case.size[axis]
        assert set(geometry.lines(case, axis)) <= set(f.tolist())
        r = w[1:] / w[:-1]
        assert np.maximum(r, 1 / r).max() <= 1.2 + 1e-9
        need = mesh.advisor.targets(case).cells_gap
        for lo, hi in geometry.passages(case, axis):
            assert ((f[:-1] >= lo) & (f[1:] <= hi)).sum() >= need
    area = np.outer(np.diff(y), np.diff(x))[geometry.mask(case, x, y) > 0].sum()
    exact = sum((s.max[0] - s.min[0]) * (s.max[1] - s.min[1]) for s in case.solids)
    assert area == pytest.approx(exact, rel=1e-12, abs=1e-14)
    assert sum(n for _, n in m["cell_solid_rle"]) == m["nx"] * m["ny"]


@pytest.mark.parametrize("name", CASES)
def test_shipped_cases_mesh(name):
    case = load_case(name)
    m = mesh.build(case)
    mesh.report(case, m)
    if case.mesh.mode == "auto":
        verify(case, m)
        assert mesh.report(case, m)["status"] == "ok"


@pytest.mark.parametrize("path", sorted(BASELINE.glob("*.npz")), ids=lambda p: p.stem)
def test_zones_reproduce_original_grids(path):
    ref, m = np.load(path), mesh.build(load_case(path.stem))
    for key in ("x_faces", "y_faces"):
        np.testing.assert_allclose(m[key], ref[key], rtol=0, atol=1e-14)


@pytest.mark.parametrize("seed", range(40))
def test_random_geometries(seed):
    """Any valid random geometry gets a mesh that keeps every guarantee."""
    rng = random.Random(seed)
    size = (rng.uniform(1, 8), rng.uniform(0.5, 2))
    boxes = []
    for _ in range(rng.randint(0, 4)):
        lo = [rng.uniform(0.02, 0.8) * s for s in size]
        box = (lo, [min(a + rng.uniform(0.05, 0.3) * s, 0.97 * s) for a, s in zip(lo, size)])
        if all(any(box[0][a] >= b[1][a] or b[0][a] >= box[1][a] for a in (0, 1)) for b in boxes):
            boxes.append(box)
    try:
        case = make(boxes, size, Re=10 ** rng.uniform(1, 3.5), inlet=rng.random() < 0.6,
                    level=rng.choice(["coarse", "medium", "fine"]))
        m = mesh.build(case)
    except CaseError as e:
        assert "regions" in str(e)          # never a failure of the mesher itself
        pytest.skip(f"rejected with an explanation: {e}")
    verify(case, m)


def test_narrow_gap_gets_enough_cells():
    case = make([((0.4, 0.0), (0.6, 0.48)), ((0.4, 0.5), (0.6, 1.0))], (1.0, 1.0))
    verify(case, mesh.build(case))


def test_finer_levels_have_more_cells():
    n = [mesh.build(make([((0.4, 0.4), (0.6, 0.6))], level=v))["nx"]
         for v in ("coarse", "medium", "fine")]
    assert n[0] < n[1] < n[2]


def test_refine_box_is_respected():
    case = make(refine=[{"min": [0.2, 0.2], "max": [0.3, 0.3], "h": 0.004}])
    x = np.array(mesh.build(case)["x_faces"])
    inside = (x[:-1] >= 0.2) & (x[1:] <= 0.3)
    assert np.diff(x)[inside].max() <= 0.004 * 1.15


def test_step_inlet_covers_only_the_opening():
    m = mesh.build(load_case("backward_step"))
    inlet = next(p for p in m["patches"] if p["name"] == "inlet")
    assert (inlet["lo"], inlet["hi"]) == (0.5, 1.0)
    assert m["y_faces"][inlet["first"]] == 0.5 and inlet["last"] == m["ny"]


def problem(d):
    with pytest.raises(CaseError) as e:
        parse_case(d, Path("test.toml"))
    return str(e.value)


def test_explained_errors():
    assert "overlap" in problem(data([((.1, .1), (.5, .5)), ((.4, .4), (.8, .8))]))
    assert "regions" in problem(data([((.4, 0.), (.6, 1.))]))
    assert "leaves the domain" in problem(data([((.5, .5), (1.5, .6))]))
    d = data(); d["boundary"].pop()
    assert "no boundary condition" in problem(d)
    d = data(); d["boundary"][0].update(type="inlet", velocity=[1.0, 0.0])
    assert "no outlet" in problem(d)
    d = data(); d["boundary"][0].update(type="inlet", velocity=[-1.0, 0.0])
    assert "into the domain" in problem(d)
    d = data(); d["solid"] = [{"shape": "circle"}]
    assert "reserved" in problem(d)
    d = data(); d["mesh"]["levle"] = "fine"
    assert "unknown entry 'levle'" in problem(d)
    d = data(); d["boundary"].append({"name": "x", "side": "west", "type": "wall", "range": [.2, .4]})
    assert "overlap" in problem(d)


def test_report_flags_bad_grids():
    rep = mesh.report(c := load_case("square_cylinder"), mesh.build(c))
    jump = next(i for i in rep["items"] if i["key"] == "growth_y")
    assert jump["status"] == "error" and jump["advice"]
    d = data(); d["time"] = {"dt": 1.0}
    c = parse_case(d, Path("t.toml"))
    rep = mesh.report(c, mesh.build(c))
    assert next(i for i in rep["items"] if i["key"] == "time_step")["status"] == "error"


def test_narrow_passage_is_reported():
    def keys(y):
        case = make([((.4, y), (.6, .6))])
        return {i["key"] for i in mesh.report(case, mesh.build(case))["items"]}
    assert "narrow" in keys(0.01) and "narrow" not in keys(0.0) | keys(0.3)


def test_saved_mesh_round_trips(tmp_path):
    case = load_case("two_obstacles")
    m = mesh.build(case)
    mesh.save(case, m, mesh.report(case, m), tmp_path)
    assert json.loads((tmp_path / "mesh.json").read_text()) == m


def test_hash_follows_geometry():
    text = load_case("l_cavity").path.read_text()
    a = parse_case(tomllib.loads(text), Path("a.toml"))
    b = parse_case(tomllib.loads(text.replace("max = [1.0, 0.5]", "max = [1.0, 0.4]")), Path("a.toml"))
    assert a.mesh_hash() != b.mesh_hash()
