"""What the viewer can do, without the web server.

The local server and the browser version (web/) both call App.get and App.post.
"""
from __future__ import annotations

import json
import threading
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import tomlkit
from tomlkit.exceptions import TOMLKitError

from .. import mesh as meshmod
from .. import run as runmod
from ..case import ROOT, CaseError, all_cases, create_case, find_case, load_case, parse_case
from . import results as resmod
from .edits import EDITABLE, apply_edits

EDITS = ("settings", "solids", "boundaries", "setup")


def payload(case):
    m = meshmod.build(case)
    s, p, t, f = case.mesh, case.physics, case.time, case.frames
    return {
        "name": case.name, "file": str(case.path), "size": case.size,
        "solids": [{"name": o.name, "min": o.min, "max": o.max, "temperature": o.temperature}
                   for o in case.solids],
        "boundaries": [{"name": b.name, "side": b.side, "type": b.type,
                        "range": b.range, "velocity": b.velocity, "profile": b.profile,
                        "temperature": b.temperature} for b in case.boundaries],
        "physics": {"energy": p.energy, "velocity": p.velocity, "Re": p.Re},
        "setup": {"physics": {k: getattr(p, k) for k in ("Re", "Ra", "Pr", "length", "velocity")},
                  "time": {"dt": t.dt, "t_end": t.t_end, "max_steps": t.max_steps,
                           "steady_tol": t.steady_tol},
                  "output": {"frame_interval": f.interval, "frame_start": f.start}},
        "settings": {"mode": s.mode, **{k: getattr(s, k) for k in EDITABLE}},
        "mesh": m, "report": meshmod.report(case, m),
        "label": meshmod.default_label(case), "results": resmod.available(case)}


class App:
    def __init__(self, ref: str, job):
        self.path = find_case(ref)
        self.job = job
        self.lock = threading.Lock()

    def get(self, address: str):
        """(status, answer) of a GET request."""
        url = urlsplit(address)
        query = {k: v[0] for k, v in parse_qs(url.query).items()}
        make = {
            "/api/case": lambda: payload(load_case(self.path)),
            "/api/cases": lambda: {"cases": all_cases(), "open": self.path.parent.name},
            "/api/source": lambda: {"text": self.path.read_text(encoding="utf-8")},
            "/api/stamp": lambda: {"stamp": self.path.stat().st_mtime_ns // 1000,
                                   "file": str(self.path), "run": self.job.status()},
            "/api/results": lambda: resmod.payload(load_case(self.path), query.get("label", "")),
            "/api/frame": lambda: resmod.frame(load_case(self.path), query.get("label", ""),
                                               query.get("step", ""), query.get("field", "")),
            "/api/live": lambda: resmod.live(self.job.folder),
        }.get(url.path)
        return self._answer(make)

    def post(self, address: str, body: dict):
        if not isinstance(body, dict):
            return 400, {"problems": ["bad request"]}
        edits = [body.get(k) for k in EDITS]
        make = {
            "/api/mesh": lambda: payload(self._edited(edits)[0]),
            "/api/save": lambda: self._save(edits),
            "/api/run": lambda: self._run(edits, body.get("replace") is True),
            "/api/stop": self._stop,
            "/api/open": lambda: self._open(body.get("name")),
            "/api/new": lambda: self._new(body.get("name")),
        }.get(address)
        return self._answer(make)

    def _answer(self, make):
        if make is None:
            return 404, {"problems": ["not found"]}
        try:
            with self.lock:
                return 200, make()
        except CaseError as e:
            return 422, {"problems": e.problems}
        except OSError as e:
            return 500, {"problems": [str(e)]}

    def _stop(self):
        self.job.stop()
        return {"run": self.job.status()}

    def _open(self, name):
        if name not in all_cases():
            raise CaseError(f"there is no case '{name}'")
        if self.job.busy():
            raise CaseError("wait for the run to end, or stop it, before opening another case")
        self.path = find_case(name)
        self.job.forget()
        return {}

    def _new(self, name):
        if self.job.busy():
            raise CaseError("wait for the run to end, or stop it, before making another case")
        self.path = create_case(name if isinstance(name, str) else "", self.path)
        self.job.forget()
        return {}

    def _edited(self, edits):
        try:
            doc = tomlkit.parse(self.path.read_text(encoding="utf-8"))
        except (TOMLKitError, UnicodeDecodeError) as e:
            raise CaseError(f"{self.path}: {e}") from None
        apply_edits(doc, *edits)
        return parse_case(doc.unwrap(), self.path), tomlkit.dumps(doc)

    def _run(self, edits, replace):
        if self.job.busy():
            raise CaseError("a run is already in progress")
        case, _ = self._edited(edits)
        if (meshmod.run_dir(case) / "results").exists() and not replace:
            raise CaseError("this case already has results")
        out = self._save(edits, run=True)
        case = load_case(self.path)
        self.job.start(case, meshmod.run_dir(case), runmod.config(case, out["mesh"]))
        return {**out, "run": self.job.status()}

    def _save(self, edits, run=False):
        case, text = self._edited(edits)
        out = payload(case)                       # a case that cannot be meshed is never written
        if run and out["report"]["status"] == "error":
            raise CaseError(["The mesh has errors, so it was not run:"]
                            + [i["text"] for i in out["report"]["items"] if i["status"] == "error"])
        if run:
            runmod.config(case, out["mesh"])      # nor one that cannot be run
        if any(e is not None for e in edits):
            meshmod.write_text(case.path, text)
        folder = meshmod.run_dir(case)
        meshmod.save(case, out["mesh"], out["report"], folder)
        path = folder / "mesh.json"
        out["saved"] = str(path.relative_to(ROOT) if path.is_relative_to(ROOT) else path)
        return out


def answer(app: App, method: str, address: str, body: str | None) -> tuple[int, str]:
    """The same with JSON text on both ends."""
    if method == "GET":
        status, out = app.get(address)
    else:
        try:
            status, out = app.post(address, json.loads(body or "{}"))
        except ValueError:
            status, out = 400, {"problems": ["bad request"]}
    return status, json.dumps(out)
