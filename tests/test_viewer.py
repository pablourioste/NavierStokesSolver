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
