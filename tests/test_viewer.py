"""Viewer server: preview, save and refusal of foreign requests."""
import base64
import http.client
import json
import re
import shutil
import threading
import time

import numpy as np
import pytest
import tomlkit

from nsflow import mesh, post, run
from nsflow.case import CASES_DIR, CaseError, load_case
from nsflow.viewer import server

CASES = sorted(p.parent.name for p in CASES_DIR.glob("*/case.toml"))
SETTINGS = {"level": "coarse", "growth": 1.08, "cells_gap": 12, "h_wall": None, "h_max": None}
needs_solver = pytest.mark.skipif(not run.SOLVER.exists(), reason="build the solver first")


@pytest.fixture
def serve(tmp_path, monkeypatch):
    monkeypatch.setattr(mesh, "RUNS_DIR", tmp_path / "runs")
    monkeypatch.setattr(server, "ROOT", tmp_path)
    running = []

    def start(name):
        (tmp_path / name).mkdir()
        path = tmp_path / name / "case.toml"
        shutil.copy(CASES_DIR / name / "case.toml", path)
        s = server.make_server(str(path))
        threading.Thread(target=s.serve_forever, daemon=True).start()
        running.append(s)

        def call(url, body=None, **headers):
            c = http.client.HTTPConnection("127.0.0.1", s.server_address[1], timeout=30)
            if body is None:
                c.request("GET", url, headers=headers)
            else:
                c.request("POST", url, json.dumps(body),
                          {"Content-Type": "application/json", **headers})
            r = c.getresponse()
            raw = r.read()
            return r.status, json.loads(raw) if url != "/" else raw
        return path, call
    yield start
    for s in running:
        s.job.stop()
        s.job.join()
        s.shutdown()
        s.server_close()


@pytest.mark.parametrize("name", CASES)
def test_preview_save_and_remesh_agree(serve, tmp_path, name):
    path, call = serve(name)
    before = path.read_text()
    assert call("/api/case")[0] == 200
    status, preview = call("/api/mesh", {"settings": SETTINGS})
    assert status == 200 and path.read_text() == before      # a preview writes nothing
    status, saved = call("/api/save", {"settings": SETTINGS})
    assert status == 200
    again = mesh.build(load_case(path))                       # what "ns mesh" does
    stored = json.loads((tmp_path / "runs" / name / "coarse" / "mesh.json").read_text())
    assert again == stored == saved["mesh"]
    assert preview["mesh"]["x_faces"] == again["x_faces"]
    comments = [s for s in before.split("\n") if s.startswith("#")]
    assert all(c in path.read_text() for c in comments)


def test_bad_settings_are_not_saved(serve):
    path, call = serve("l_cavity")
    before = path.read_text()
    for bad in ({**SETTINGS, "growth": 3}, {**SETTINGS, "h_wall": 1e-9}, {"mode": "zones"}):
        status, body = call("/api/save", {"settings": bad})
        assert status == 422 and body["problems"]
    assert path.read_text() == before


def test_foreign_requests_are_refused(serve):
    _, call = serve("l_cavity")
    assert call("/api/case", Host="evil.example")[0] == 403
    assert call("/api/save", {"settings": SETTINGS}, Origin="http://evil.example")[0] == 403
    assert call("/")[0] == 200


def solids_of(path):
    return {s.name: (s.min, s.max) for s in load_case(path).solids}


def test_edit_solids(serve):
    path, call = serve("two_obstacles")
    solids = [{"was": "front", "name": "lead", "min": [1.0, 0.25], "max": [1.2, 0.5]},
              {"was": None, "name": "new", "min": [2.5, 0.0], "max": [2.75, 0.3]}]
    before = path.read_text()
    assert call("/api/mesh", {"settings": SETTINGS, "solids": solids})[0] == 200
    assert path.read_text() == before
    status, saved = call("/api/save", {"settings": SETTINGS, "solids": solids})
    assert status == 200
    assert solids_of(path) == {"lead": ((1.0, 0.25), (1.2, 0.5)), "new": ((2.5, 0.0), (2.75, 0.3))}
    case = load_case(path)
    assert case.monitors == ["forces:lead"]             # renamed and deleted ones followed
    assert mesh.build(case) == saved["mesh"]
    assert "# Two square cylinders in tandem" in path.read_text()


def test_solids_can_be_removed_and_added_from_scratch(serve):
    path, call = serve("square_cylinder")
    assert call("/api/save", {"settings": SETTINGS, "solids": []})[0] == 200
    assert solids_of(path) == {} and load_case(path).monitors == []
    box = [{"was": None, "name": "box", "min": [1, 0.5], "max": [1.25, 0.75]}]
    assert call("/api/save", {"settings": SETTINGS, "solids": box})[0] == 200
    assert solids_of(path) == {"box": ((1.0, 0.5), (1.25, 0.75))}


def test_invalid_solids_are_not_saved(serve):
    path, call = serve("two_obstacles")
    before = path.read_text()
    good = {"was": "front", "name": "front", "min": [1.0, 0.4], "max": [1.2, 0.5]}
    for bad in ([good, {**good, "was": None, "name": "over"}], [{**good, "max": [9, 9]}],
                [{**good, "name": "a/b"}], [{**good, "min": [None, 0]}], "x"):
        status, body = call("/api/save", {"settings": SETTINGS, "solids": bad})
        assert status == 422 and body["problems"], bad
    assert path.read_text() == before


def bc(name, side, extent, type="wall", was=None, velocity=(0, 0), profile="uniform", temperature=None):
    return {"was": was, "name": name, "side": side, "range": list(extent), "type": type,
            "velocity": list(velocity), "profile": profile, "temperature": temperature}


def test_edit_boundaries(serve):
    path, call = serve("two_obstacles")
    before = path.read_text()
    _, shown = call("/api/case")
    same = [{**b, "was": b["name"]} for b in shown["boundaries"]]
    assert call("/api/save", {"boundaries": same})[0] == 200
    assert path.read_text() == before                         # nothing changed, nothing rewritten
    new = [bc("in", "west", (0, 1), "inlet", "inlet", (1, 0.5), "parabolic"),
           bc("outlet", "east", (0.5, 1), "outlet", "outlet"),
           bc("low", "east", (0, 0.5)),
           bc("wall_north", "north", (0, 5), "symmetry", "wall_north"),
           bc("belt", "south", (0, 5), "wall", "wall_south", (2, 0))]
    status, saved = call("/api/save", {"settings": SETTINGS, "boundaries": new})
    assert status == 200
    case = load_case(path)
    assert [(b.name, b.side, b.range, b.type, b.velocity, b.profile) for b in case.boundaries] == [
        (b["name"], b["side"], tuple(b["range"]), b["type"], tuple(b["velocity"]), b["profile"])
        for b in (new[0], new[1], new[3], new[4], new[2])]
    assert mesh.build(case) == saved["mesh"]
    assert "# Two square cylinders in tandem" in path.read_text()


def test_conditions_keep_a_hand_tuned_grid(serve):
    path, call = serve("square_cylinder")
    _, shown = call("/api/case")
    items = [{**b, "was": b["name"]} for b in shown["boundaries"]]
    items[0]["velocity"] = [1.5, 0]
    status, saved = call("/api/save", {"settings": None, "solids": None, "boundaries": items})
    assert status == 200 and load_case(path).mesh.mode == "zones"
    assert saved["mesh"]["x_faces"] == shown["mesh"]["x_faces"]


def test_edit_temperatures(serve):
    path, call = serve("differentially_heated_cavity")
    _, shown = call("/api/case")
    assert shown["physics"]["energy"]
    items = [{**b, "was": b["name"]} for b in shown["boundaries"]]
    hot = next(b for b in items if b["temperature"])
    hot["temperature"] = None
    box = {"was": None, "name": "heater", "min": [0.4, 0.4], "max": [0.6, 0.6], "temperature": 0.75}
    assert call("/api/save", {"settings": SETTINGS, "solids": [box], "boundaries": items})[0] == 200
    case = load_case(path)
    assert case.solids[0].temperature == 0.75
    assert next(b for b in case.boundaries if b.name == hot["name"]).temperature is None


def test_invalid_boundaries_are_not_saved(serve):
    path, call = serve("two_obstacles")
    before = path.read_text()
    _, shown = call("/api/case")
    good = [{**b, "was": b["name"]} for b in shown["boundaries"]]
    for bad in (good[:-1], [*good[:-1], {**good[-1], "range": [0, 9]}], [*good, {**good[0], "was": None}],
                [*good[:-1], {**good[-1], "side": "up"}], [*good[:-1], {**good[-1], "type": "slip"}],
                [*good[:-1], {**good[-1], "velocity": [None, 0]}], "x"):
        status, body = call("/api/save", {"boundaries": bad})
        assert status == 422 and body["problems"], bad
    assert path.read_text() == before


# ---- running and results ----------------------------------------------------
def shorten(path, steps):
    """The case with a fixed number of steps and no early stop."""
    doc = tomlkit.parse(path.read_text())
    doc["time"] = {"dt": 1e-3, "max_steps": steps, "steady_tol": 0.0}
    path.write_text(tomlkit.dumps(doc))


def wait(call, done, seconds=60):
    end = time.monotonic() + seconds
    while time.monotonic() < end:
        run = call("/api/stamp")[1]["run"]
        if done(run):
            return run
        time.sleep(0.05)
    raise AssertionError(f"timed out: {run}")


def decode(s):
    return np.frombuffer(base64.b64decode(s), "<f4")


@needs_solver
def test_run_and_results(serve, tmp_path):
    path, call = serve("l_cavity")
    shorten(path, 150)
    assert call("/api/case")[1]["results"] == []
    assert call("/api/results?label=coarse")[0] == 422
    status, out = call("/api/run", {"settings": SETTINGS})
    assert status == 200 and out["run"]["state"] == "running" and out["run"]["steps"] == 150
    assert call("/api/run", {"replace": True})[0] == 422            # one at a time
    assert wait(call, lambda r: not r["busy"])["state"] == "done"

    case = load_case(path)
    results = mesh.run_dir(case) / "results"
    assert (results / "figures" / "speed.png").exists()
    assert call("/api/case")[1]["results"] == [{"label": "coarse", "current": True}]
    status, got = call("/api/results?label=coarse")
    assert status == 200 and got["current"] and got["summary"]["steps"] == 150
    m, _, F = post.load(results)
    nx, ny = m["nx"], m["ny"]
    fields = {f["name"]: decode(f["data"]) for f in got["fields"]}
    assert len(fields["speed"]) == nx * ny and len(fields["vorticity"]) == (nx + 1) * (ny + 1)
    k = nx * (ny - 1) + 3                                            # next to the lid
    assert np.isclose(fields["speed"][k], np.hypot(F.u_centre(), F.v_centre()).flat[k])
    assert np.isnan(fields["speed"]).sum() == nx * ny - call("/api/case")[1]["report"]["cells"]["fluid"]

    # Existing results are only replaced on request, and are marked once the case changes.
    status, body = call("/api/run", {})
    assert status == 422 and "already has results" in body["problems"][0]
    path.write_text(path.read_text().replace("max_steps = 150", "max_steps = 151"))
    assert call("/api/case")[1]["results"] == [{"label": "coarse", "current": False}]


@needs_solver
def test_stop_keeps_results(serve):
    path, call = serve("l_cavity")
    shorten(path, 10_000_000)
    assert call("/api/run", {"settings": SETTINGS})[0] == 200
    assert wait(call, lambda r: r["step"] > 0)["left"] > 0
    assert call("/api/stop", {})[1]["run"]["stopping"]
    assert wait(call, lambda r: not r["busy"])["state"] == "done"
    assert call("/api/results?label=coarse")[1]["summary"]["status"] == "interrupted"


@needs_solver
def test_failed_run_is_reported(serve, monkeypatch):
    path, call = serve("l_cavity")
    shorten(path, 5000)
    real = server.runmod.config
    monkeypatch.setattr(server.runmod, "config", lambda c, m: {**real(c, m), "dt": 1.0})
    assert call("/api/run", {"settings": SETTINGS})[0] == 200
    run = wait(call, lambda r: not r["busy"])
    assert run["state"] == "failed" and "diverged" in run["problems"][0]
    assert call("/api/results?label=coarse")[0] == 422


def test_mesh_with_errors_is_not_run(serve):
    path, call = serve("l_cavity")
    path.write_text(path.read_text().replace("[time]", "[time]\ndt = 1.0", 1)
                    if "dt =" not in path.read_text() else
                    re.sub(r"dt = .*", "dt = 1.0", path.read_text()))
    before = path.read_text()
    status, body = call("/api/run", {"settings": SETTINGS})
    assert status == 422 and "errors" in body["problems"][0] and path.read_text() == before


def test_results_label_cannot_leave_the_folder(serve):
    _, call = serve("l_cavity")
    assert call("/api/results?label=../../x")[0] == 422
    assert call("/api/results")[0] == 422


def test_two_runs_cannot_share_a_folder(tmp_path):
    with run._claim(tmp_path), pytest.raises(CaseError, match="another run"):
        with run._claim(tmp_path):
            pass
