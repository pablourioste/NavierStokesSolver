"""Local web server of the viewer, bound to 127.0.0.1."""
from __future__ import annotations

import os
import platform
import shutil
import subprocess
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from ..case import CaseError
from .app import App, answer
from .job import Job

PAGE = Path(__file__).with_name("index.html")


def _codespaces_host(port):
    """Public address of a port when running in GitHub Codespaces, else None."""
    name = os.environ.get("CODESPACE_NAME")
    domain = os.environ.get("GITHUB_CODESPACES_PORT_FORWARDING_DOMAIN")
    return f"{name}-{port}.{domain}" if name and domain else None


class Handler(BaseHTTPRequestHandler):
    app = None              # one per server, see make_server

    def log_message(self, *args):
        pass

    def _allowed(self):
        # Only pages served from this address may talk to the server.
        port = self.server.server_address[1]
        hosts = {f"127.0.0.1:{port}", f"localhost:{port}"}
        origins = {f"http://{h}" for h in hosts}
        if public := _codespaces_host(port):
            hosts.add(public)
            origins.add(f"https://{public}")
        origin = self.headers.get("Origin")
        return self.headers.get("Host") in hosts and (origin is None or origin in origins)

    def _send(self, status, body, kind="application/json"):
        body = body if isinstance(body, bytes) else body.encode()
        self.send_response(status)
        self.send_header("Content-Type", f"{kind}; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if not self._allowed():
            return self._send(403, '{"problems": ["forbidden"]}')
        if self.path == "/":
            return self._send(200, PAGE.read_bytes(), "text/html")
        self._send(*answer(self.app, "GET", self.path, None))

    def do_POST(self):
        # Read the body even when refusing: closing early would reset the connection.
        try:
            n = int(self.headers.get("Content-Length", 0))
            if not 0 <= n <= 100_000:
                raise ValueError
            raw = self.rfile.read(n).decode()
        except ValueError:
            return self._send(400, '{"problems": ["bad request"]}')
        if not self._allowed() or self.headers.get("Content-Type") != "application/json":
            return self._send(403, '{"problems": ["forbidden"]}')
        self._send(*answer(self.app, "POST", self.path, raw))


def make_server(ref: str, port: int = 0) -> ThreadingHTTPServer:
    app = App(ref, Job())
    server = ThreadingHTTPServer(("127.0.0.1", port), type("CaseHandler", (Handler,), {"app": app}))
    server.job = app.job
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
    port = httpd.server_address[1]
    public = _codespaces_host(port)
    url = f"https://{public}/" if public else f"http://127.0.0.1:{port}/"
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
