#!/usr/bin/env python3
"""Try the browser version: python3 web/check.py [URL].

Without a URL it serves web/dist. Needs playwright. Opens the stored results,
runs a short case, and compares it with the native solver.
"""
import functools
import json
import subprocess
import sys
import threading
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parent
ROOT = WEB.parent
STEPS = 400


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


def native():
    """The same short run with nssolve."""
    sys.path.insert(0, str(ROOT / "python"))
    import tomlkit
    from nsflow import mesh, run
    from nsflow.case import CASES_DIR, parse_case
    path = CASES_DIR / "l_cavity" / "case.toml"
    doc = tomlkit.parse(path.read_text())
    doc["time"].pop("t_end", None)
    doc["time"]["max_steps"] = STEPS
    case = parse_case(doc.unwrap(), path)
    m = mesh.build(case)
    out = ROOT / "runs" / "web_check"
    out.mkdir(parents=True, exist_ok=True)
    (out / "mesh.json").write_text(json.dumps(m))
    (out / "run.json").write_text(json.dumps(run.config(case, m)))
    subprocess.run([run.SOLVER, out, out / "out"], check=True, stdout=subprocess.DEVNULL)
    return json.loads((out / "out" / "summary.json").read_text())


def main():
    url = sys.argv[1] if len(sys.argv) > 1 else None
    if not url:
        server = ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=WEB / "dist"))
        threading.Thread(target=server.serve_forever, daemon=True).start()
        url = f"http://127.0.0.1:{server.server_address[1]}/"
    expected = native()
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1400, "height": 900})
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.on("console", lambda m: print("console:", m.text) if m.type == "error" else None)
        page.goto(url)
        try:
            page.wait_for_function("typeof R !== 'undefined' && R && R.times.length > 20 && mode === 'results'", timeout=120_000)
            page.evaluate("seek(20)")
            page.wait_for_function("R.last && R.at === 20")
            page.screenshot(path=WEB / "check-results.png")

            page.select_option("#case", "l_cavity")
            page.wait_for_function("D && D.name === 'l_cavity' && savable && !live.busy", timeout=30_000)
            page.fill("[name='time.t_end']", "")
            page.fill("[name='time.max_steps']", str(STEPS))
            page.wait_for_function("setupChanged && savable")
            page.click("#run")
            page.wait_for_function("live.state === 'running'", timeout=30_000)
            page.wait_for_function("live.state === 'failed' || live.state === 'done' && R && R.label === D.label", timeout=120_000)
        finally:
            page.screenshot(path=WEB / "check-run.png")
        live, got = page.evaluate("[live, R && R.summary]")
        assert live["state"] == "done", live
        # Again, and stop it half way.
        page.on("dialog", lambda d: d.accept())
        page.click("text=Mesh >> nth=0")
        page.fill("[name='time.max_steps']", "1000000")
        page.wait_for_function("savable && !live.busy")
        page.click("#run")
        page.wait_for_function("live.state === 'running' && live.step > 100", timeout=60_000)
        page.wait_for_function("Live", timeout=10_000)
        page.click("#stop")
        page.wait_for_function("live.state === 'done' && R && R.summary.status === 'interrupted'", timeout=60_000)
        page.screenshot(path=WEB / "check-stopped.png")
        browser.close()
    assert not errors, errors
    assert got["steps"] == expected["steps"] == STEPS, (got, expected)
    a, b = got["change_rate"], expected["change_rate"]
    assert abs(a - b) <= 1e-6 * abs(b), f"change rate {a} in the browser, {b} natively"
    print(f"ok: {STEPS} steps in {got['seconds']:.1f} s in the browser, {expected['seconds']:.1f} s natively; "
          f"change rate {a:.10g} and {b:.10g}")


if __name__ == "__main__":
    main()
