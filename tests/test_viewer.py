"""Viewer server: preview, save and refusal of foreign requests."""
import http.client
import json
import shutil
import threading

import pytest

from nsflow import mesh
from nsflow.case import CASES_DIR, load_case
from nsflow.viewer import server

CASES = sorted(p.parent.name for p in CASES_DIR.glob("*/case.toml"))
SETTINGS = {"level": "coarse", "growth": 1.08, "cells_gap": 12, "h_wall": None, "h_max": None}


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
