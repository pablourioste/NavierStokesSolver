"""Local viewer: a standard-library web server bound to 127.0.0.1."""
from __future__ import annotations

import json
import platform
import shutil
import subprocess
import threading
import webbrowser
from dataclasses import replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import tomlkit

from .. import mesh as meshmod
from ..case import ROOT, CaseError, load_case, mesh_settings

PAGE = Path(__file__).with_name("index.html")
EDITABLE = ("level", "growth", "cells_gap", "h_wall", "h_max")


def _with_settings(case, settings):
    """Case with the viewer's settings; None means 'as in the file'."""
    if settings is None:
        return case
    problems = []
    if not isinstance(settings, dict) or set(settings) - set(EDITABLE):
        raise CaseError("unexpected settings")
    table = {k: v for k, v in settings.items() if v is not None}
    new = mesh_settings({"mode": "auto", **table}, case.size, problems)
    if problems:
        raise CaseError(problems)
    return replace(case, mesh=replace(new, refine=case.mesh.refine))


def _payload(case):
    m = meshmod.build(case)
    s = case.mesh
    return {
        "name": case.name, "file": str(case.path), "size": case.size,
        "solids": [{"name": o.name, "min": o.min, "max": o.max} for o in case.solids],
        "boundaries": [{"name": b.name, "side": b.side, "type": b.type,
                        "moving": b.type == "wall" and b.velocity != (0.0, 0.0),
                        "temperature": b.temperature} for b in case.boundaries],
        "settings": {"mode": s.mode, **{k: getattr(s, k) for k in EDITABLE}},
        "mesh": m, "report": meshmod.report(case, m)}


def write_settings(path: Path, settings: dict):
    """Update [mesh] in the case file, keeping comments and everything else."""
    doc = tomlkit.parse(path.read_text(encoding="utf-8"))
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
    meshmod.write_text(path, tomlkit.dumps(doc))


class Handler(BaseHTTPRequestHandler):
    case_ref = ""
    lock = threading.Lock()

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
            return self._answer(lambda: {"stamp": Path(self.case_ref).stat().st_mtime_ns // 1000})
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
            settings = json.loads(raw)["settings"]
        except (ValueError, KeyError, TypeError):
            return self._send(400, {"problems": ["bad request"]})
        if self.path == "/api/mesh":
            return self._answer(lambda: _payload(_with_settings(load_case(self.case_ref), settings)))
        if self.path == "/api/save":
            return self._answer(lambda: self._save(settings))
        self._send(404, {"problems": ["not found"]})

    def _save(self, settings):
        case = _with_settings(load_case(self.case_ref), settings)
        meshmod.build(case)                       # never write settings that fail to mesh
        if settings is not None:
            write_settings(case.path, settings)
            case = load_case(self.case_ref)
        out = _payload(case)
        folder = meshmod.run_dir(case)
        meshmod.save(case, out["mesh"], out["report"], folder)
        out["saved"] = str((folder / "mesh.json").relative_to(ROOT))
        return out


def make_server(ref: str, port: int = 0) -> ThreadingHTTPServer:
    from ..case import find_case
    handler = type("CaseHandler", (Handler,), {"case_ref": str(find_case(ref))})
    return ThreadingHTTPServer(("127.0.0.1", port), handler)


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
        httpd.server_close()
