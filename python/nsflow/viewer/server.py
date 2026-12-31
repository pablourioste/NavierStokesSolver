"""Local viewer: a standard-library web server bound to 127.0.0.1."""
from __future__ import annotations

import json
import platform
import shutil
import subprocess
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

import tomlkit
from tomlkit.exceptions import TOMLKitError

from .. import mesh as meshmod
from ..case import ROOT, CaseError, load_case, parse_case

PAGE = Path(__file__).with_name("index.html")
EDITABLE = ("level", "growth", "cells_gap", "h_wall", "h_max")


def apply_edits(doc, settings, solids):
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


def _apply_solids(doc, solids):
    """solids: [{was, name, min, max}]; 'was' is the name in the file, if any."""
    def pair(v):
        return (isinstance(v, list) and len(v) == 2
                and all(isinstance(a, (int, float)) and not isinstance(a, bool) for a in v))
    if not isinstance(solids, list) or not all(
            isinstance(s, dict) and isinstance(s.get("name"), str)
            and pair(s.get("min")) and pair(s.get("max")) for s in solids):
        raise CaseError("unexpected solids")

    names = {s.get("was"): s["name"] for s in solids if s.get("was")}
    old = [str(t.get("name", f"solid{k + 1}")) for k, t in enumerate(doc.get("solid", []))]
    for k in reversed(range(len(old))):
        if old[k] not in names:
            del doc["solid"][k]
    kept = [n for n in old if n in names]
    for k, name in enumerate(kept):
        new = next(s for s in solids if s.get("was") == name)
        table = doc["solid"][k]
        for key in ("name", "min", "max"):
            if key not in table or table[key] != new[key]:
                table[key] = new[key]
    added = [s for s in solids if s.get("was") not in kept]
    if added and not kept:
        if "solid" in doc:
            del doc["solid"]
        doc["solid"] = tomlkit.aot()
    for s in added:
        t = tomlkit.table()
        t.update({"name": s["name"], "shape": "rect", "min": s["min"], "max": s["max"]})
        t.add(tomlkit.nl())
        doc["solid"].append(t)
    if not solids and "solid" in doc:
        del doc["solid"]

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
        "solids": [{"name": o.name, "min": o.min, "max": o.max} for o in case.solids],
        "boundaries": [{"name": b.name, "side": b.side, "type": b.type,
                        "moving": b.type == "wall" and b.velocity != (0.0, 0.0),
                        "temperature": b.temperature} for b in case.boundaries],
        "settings": {"mode": s.mode, **{k: getattr(s, k) for k in EDITABLE}},
        "mesh": m, "report": meshmod.report(case, m)}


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
            body = json.loads(raw)
            edits = body.get("settings"), body.get("solids")
        except (ValueError, AttributeError):
            return self._send(400, {"problems": ["bad request"]})
        if self.path == "/api/mesh":
            return self._answer(lambda: _payload(self._edited(edits)[0]))
        if self.path == "/api/save":
            return self._answer(lambda: self._save(edits))
        self._send(404, {"problems": ["not found"]})

    def _edited(self, edits):
        path = Path(self.case_ref)
        try:
            doc = tomlkit.parse(path.read_text(encoding="utf-8"))
        except (TOMLKitError, UnicodeDecodeError) as e:
            raise CaseError(f"{path}: {e}") from None
        apply_edits(doc, *edits)
        return parse_case(doc.unwrap(), path), tomlkit.dumps(doc)

    def _save(self, edits):
        case, text = self._edited(edits)
        out = _payload(case)                      # a case that cannot be meshed is never written
        if edits != (None, None):
            meshmod.write_text(case.path, text)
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
