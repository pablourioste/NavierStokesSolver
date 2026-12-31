"""Local viewer: a standard-library web server bound to 127.0.0.1.

It shows and edits a case, runs it and shows its results.
"""
from __future__ import annotations

import json
import platform
import shutil
import subprocess
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import tomlkit
from tomlkit.exceptions import TOMLKitError

from .. import mesh as meshmod
from .. import run as runmod
from ..case import ROOT, SIDES, CaseError, load_case, parse_case
from ..geometry import axis_of
from . import results as resmod
from .job import Job

PAGE = Path(__file__).with_name("index.html")
EDITABLE = ("level", "growth", "cells_gap", "h_wall", "h_max")


def apply_edits(doc, settings=None, solids=None, boundaries=None):
    """Apply the viewer's changes to a parsed case file, keeping its comments.

    Preview and save share this function, so what is shown is what is written.
    """
    if settings is not None:
        if not isinstance(settings, dict) or set(settings) - set(EDITABLE):
            raise CaseError("unexpected settings")
        if "mesh" not in doc:
            doc["mesh"] = tomlkit.table()
        table = doc["mesh"]
        table["mode"] = "auto"
        for k in ("x", "y"):
            if k in table:
                del table[k]
        for k in EDITABLE:
            v = settings.get(k)
            if v is not None:
                table[k] = v
            elif k in table:
                del table[k]
    if solids is not None:
        _apply_solids(doc, solids)
    if boundaries is not None:
        _apply_boundaries(doc, boundaries)


def _number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _pair(v):
    return isinstance(v, list) and len(v) == 2 and all(map(_number, v))


def _sync(doc, kind, items, old, values):
    """Make the [[kind]] tables match items, touching only what changed.

    'was' is an item's name in the file, if any; old lists the names there.
    values(item) gives each entry and its default, which needs no line.
    """
    names = {i.get("was"): i["name"] for i in items if i.get("was")}
    for k in reversed(range(len(old))):
        if old[k] not in names:
            del doc[kind][k]
    kept = [n for n in old if n in names]
    for k, name in enumerate(kept):
        table = doc[kind][k]
        for key, (v, default) in values(next(i for i in items if i.get("was") == name)).items():
            if key in table and table[key] == v:
                continue
            if v != default:
                table[key] = v
            elif key in table:
                del table[key]
    added = [i for i in items if i.get("was") not in kept]
    if added and not kept:
        if kind in doc:
            del doc[kind]
        doc[kind] = tomlkit.aot()
    for i in added:
        t = tomlkit.table()
        t.update({key: v for key, (v, default) in values(i).items() if v != default})
        t.add(tomlkit.nl())
        doc[kind].append(t)
    if not items and kind in doc:
        del doc[kind]
    return names


def _apply_boundaries(doc, boundaries):
    """boundaries: [{was, name, side, type, range, velocity, profile, temperature}]"""
    if not isinstance(boundaries, list) or not all(
            isinstance(b, dict) and b.get("side") in SIDES
            and all(isinstance(b.get(k), str) for k in ("name", "type", "profile"))
            and b["name"].strip() and _pair(b.get("range")) and _pair(b.get("velocity"))
            and (b.get("temperature") is None or _number(b["temperature"])) for b in boundaries):
        raise CaseError("unexpected boundaries")
    size = doc["domain"]["size"]
    _sync(doc, "boundary", boundaries,
          [str(t.get("name", f"{t.get('side')}{k + 1}")) for k, t in enumerate(doc.get("boundary", []))],
          lambda b: {"name": (b["name"], None), "side": (b["side"], None),
                     "range": (b["range"], [0, size[axis_of(b["side"])]]), "type": (b["type"], None),
                     "velocity": (b["velocity"], [0, 0]), "profile": (b["profile"], "uniform"),
                     "temperature": (b.get("temperature"), None)})


def _apply_solids(doc, solids):
    """solids: [{was, name, min, max, temperature}]"""
    if not isinstance(solids, list) or not all(
            isinstance(s, dict) and isinstance(s.get("name"), str)
            and _pair(s.get("min")) and _pair(s.get("max"))
            and (s.get("temperature") is None or _number(s["temperature"])) for s in solids):
        raise CaseError("unexpected solids")
    old = [str(t.get("name", f"solid{k + 1}")) for k, t in enumerate(doc.get("solid", []))]
    names = _sync(doc, "solid", solids, old,
                  lambda s: {"name": (s["name"], None), "shape": ("rect", "rect"), "min": (s["min"], None),
                             "max": (s["max"], None), "temperature": (s.get("temperature"), None)})

    # Monitors follow renamed solids and go away with deleted ones.
    monitors = doc.get("output", {}).get("monitors")
    if monitors is not None:
        new = []
        for m in monitors:
            kind, _, target = str(m).partition(":")
            if kind == "forces" and target in old:
                if target in names:
                    new.append(f"forces:{names[target]}")
            else:
                new.append(str(m))
        if not any(m.startswith("forces:") for m in new):
            new = [m for m in new if m != "strouhal"]
        if new != [str(m) for m in monitors]:
            doc["output"]["monitors"] = new


def _payload(case):
    m = meshmod.build(case)
    s = case.mesh
    return {
        "name": case.name, "file": str(case.path), "size": case.size,
        "solids": [{"name": o.name, "min": o.min, "max": o.max, "temperature": o.temperature}
                   for o in case.solids],
        "boundaries": [{"name": b.name, "side": b.side, "type": b.type,
                        "range": b.range, "velocity": b.velocity, "profile": b.profile,
                        "temperature": b.temperature} for b in case.boundaries],
        "physics": {"energy": case.physics.energy, "velocity": case.physics.velocity,
                    "Re": case.physics.Re},
        "settings": {"mode": s.mode, **{k: getattr(s, k) for k in EDITABLE}},
        "mesh": m, "report": meshmod.report(case, m),
        "label": meshmod.default_label(case), "results": resmod.available(case)}


class Handler(BaseHTTPRequestHandler):
    case_ref = ""
    lock = threading.Lock()
    job = None          # one per server, see make_server

    def log_message(self, *args):
        pass

    def _allowed(self):
        # Only pages served from this address may talk to the server.
        port = self.server.server_address[1]
        hosts = {f"127.0.0.1:{port}", f"localhost:{port}"}
        origin = self.headers.get("Origin")
        return (self.headers.get("Host") in hosts
                and (origin is None or origin in {f"http://{h}" for h in hosts}))

    def _send(self, status, body, kind="application/json"):
        body = body if isinstance(body, bytes) else json.dumps(body).encode()
        self.send_response(status)
        self.send_header("Content-Type", f"{kind}; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _answer(self, make):
        try:
            with self.lock:
                self._send(200, make())
        except CaseError as e:
            self._send(422, {"problems": e.problems})
        except OSError as e:
            self._send(500, {"problems": [str(e)]})

    def do_GET(self):
        if not self._allowed():
            return self._send(403, {"problems": ["forbidden"]})
        if self.path == "/":
            return self._send(200, PAGE.read_bytes(), "text/html")
        if self.path == "/api/case":
            return self._answer(lambda: _payload(load_case(self.case_ref)))
        if self.path == "/api/stamp":
            return self._answer(lambda: {"stamp": Path(self.case_ref).stat().st_mtime_ns // 1000,
                                         "run": self.job.status()})
        url = urlsplit(self.path)
        if url.path == "/api/results":
            label = parse_qs(url.query).get("label", [""])[0]
            return self._answer(lambda: resmod.payload(load_case(self.case_ref), label))
        self._send(404, {"problems": ["not found"]})

    def do_POST(self):
        # Read the body even when refusing: closing early would reset the connection.
        try:
            n = int(self.headers.get("Content-Length", 0))
            if not 0 <= n <= 100_000:
                raise ValueError
            raw = self.rfile.read(n)
        except ValueError:
            return self._send(400, {"problems": ["bad request"]})
        if not self._allowed() or self.headers.get("Content-Type") != "application/json":
            return self._send(403, {"problems": ["forbidden"]})
        try:
            body = json.loads(raw)
            edits = [body.get(k) for k in ("settings", "solids", "boundaries")]
        except (ValueError, AttributeError):
            return self._send(400, {"problems": ["bad request"]})
        if self.path == "/api/mesh":
            return self._answer(lambda: _payload(self._edited(edits)[0]))
        if self.path == "/api/save":
            return self._answer(lambda: self._save(edits))
        if self.path == "/api/run":
            return self._answer(lambda: self._run(edits, body.get("replace") is True))
        if self.path == "/api/stop":
            self.job.stop()
            return self._send(200, {"run": self.job.status()})
        self._send(404, {"problems": ["not found"]})

    def _edited(self, edits):
        path = Path(self.case_ref)
        try:
            doc = tomlkit.parse(path.read_text(encoding="utf-8"))
        except (TOMLKitError, UnicodeDecodeError) as e:
            raise CaseError(f"{path}: {e}") from None
        apply_edits(doc, *edits)
        return parse_case(doc.unwrap(), path), tomlkit.dumps(doc)

    def _run(self, edits, replace):
        if self.job.busy():
            raise CaseError("a run is already in progress")
        case, _ = self._edited(edits)
        if (meshmod.run_dir(case) / "results").exists() and not replace:
            raise CaseError("this case already has results")
        out = self._save(edits, run=True)
        case = load_case(self.case_ref)
        folder = meshmod.run_dir(case)
        self.job.start(case, folder, runmod.config(case, out["mesh"]))
        return {**out, "run": self.job.status()}

    def _save(self, edits, run=False):
        case, text = self._edited(edits)
        out = _payload(case)                      # a case that cannot be meshed is never written
        if run and out["report"]["status"] == "error":
            raise CaseError(["The mesh has errors, so it was not run:"]
                            + [i["text"] for i in out["report"]["items"] if i["status"] == "error"])
        if any(e is not None for e in edits):
            meshmod.write_text(case.path, text)
        folder = meshmod.run_dir(case)
        meshmod.save(case, out["mesh"], out["report"], folder)
        out["saved"] = str((folder / "mesh.json").relative_to(ROOT))
        return out


def make_server(ref: str, port: int = 0) -> ThreadingHTTPServer:
    from ..case import find_case
    handler = type("CaseHandler", (Handler,), {"case_ref": str(find_case(ref)), "job": Job()})
    server = ThreadingHTTPServer(("127.0.0.1", port), handler)
    server.job = handler.job
    return server


def _open_browser(url: str):
    # Under WSL without a Linux browser, hand the address to Windows.
    explorer = shutil.which("explorer.exe") if "microsoft" in platform.release().lower() else None
    if explorer:
        subprocess.run([explorer, url], check=False,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        webbrowser.open(url)


def serve(ref: str, port: int, browser: bool):
    try:
        httpd = make_server(ref, port)
    except OSError as e:
        raise CaseError(f"cannot open port {port}: {e}") from None
    url = f"http://127.0.0.1:{httpd.server_address[1]}/"
    print(f"Viewer at {url}  (Ctrl+C to stop)", flush=True)
    if browser:
        threading.Thread(target=_open_browser, args=(url,), daemon=True).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print()
    finally:
        if httpd.job.busy():
            print("Stopping the run and writing what it has...", flush=True)
            httpd.job.stop()
            httpd.job.join()
        httpd.server_close()
