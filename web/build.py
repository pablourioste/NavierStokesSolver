#!/usr/bin/env python3
"""Build the version that runs in a web page: python3 web/build.py [--out web/dist].

Needs em++ (Emscripten) and the native solver (./ns build), which computes the
results the page opens with. Try it with: python3 -m http.server -d web/dist
"""
import argparse
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WEB = ROOT / "web"
PYODIDE = "0.28.3"
TOMLKIT = "0.15.3"
DEMO = "vortex_street"
REPO = "https://github.com/pablourioste/NavierStokesSolver"


def solver(out):
    sources = [WEB / "solver.cpp", *(ROOT / "src/core").rglob("*.cpp"), *(ROOT / "src/monitors").glob("*.cpp")]
    subprocess.run([os.environ.get("EMXX", "em++"), "-std=c++17", "-O3", "-msimd128", "-fwasm-exceptions",
                    f"-I{ROOT / 'src'}", f"-I{ROOT / 'src/core'}", "-isystem", ROOT / "third_party", *sources,
                    "-sMODULARIZE=1", "-sEXPORT_NAME=createSolver", "-sALLOW_MEMORY_GROWTH=1",
                    "-sMAXIMUM_MEMORY=2GB", "-sENVIRONMENT=worker", "-sFORCE_FILESYSTEM=1",
                    "-sEXPORTED_RUNTIME_METHODS=FS", "-o", out / "solver.js"], check=True)


def demo():
    """Results of the first case, computed with the native solver."""
    sys.path.insert(0, str(ROOT / "python"))
    from nsflow import mesh, run
    from nsflow.case import load_case
    case = load_case(DEMO)
    folder = mesh.run_dir(case)
    if not (folder / "results").exists() or not run.is_current(case, folder / "results"):
        m = mesh.build(case)
        mesh.save(case, m, mesh.report(case, m), folder)
        run.solve(case, folder, force=True)
    return folder


def app(out):
    tracked = subprocess.run(["git", "ls-files", "cases"], cwd=ROOT, check=True,
                             capture_output=True, text=True).stdout.split()
    with zipfile.ZipFile(out / "app.zip", "w", zipfile.ZIP_DEFLATED) as z:
        files = [WEB / "browser.py", *(ROOT / "python/nsflow").rglob("*.py"), *(ROOT / f for f in tracked)]
        folder = demo()
        files += [p for p in folder.rglob("*") if p.is_file() and p.name != ".lock"
                  and not {"figures", "study"} & set(p.relative_to(folder).parts)]
        for f in files:
            z.write(f, f.relative_to(ROOT))


def page(out):
    html = (ROOT / "python/nsflow/viewer/index.html").read_text(encoding="utf-8")
    note = (f'<div id="online">Runs in this page: nothing is installed or uploaded, and changes are lost when you '
            f'close it. <a href="{REPO}">Code and documentation</a></div>')
    style = ("#online{padding:6px 16px;font-size:13px;border-bottom:1px solid var(--line)}#online a{color:var(--accent)}"
             "#loading{position:fixed;inset:0;display:grid;place-content:center;background:var(--bg);z-index:9;"
             "padding:24px;text-align:center}#loading[hidden]{display:none}")
    for old, new in (("<main>", "<main>" + note), ("</style>", style + "</style>"),
                     ("if(!window.nsCall)begin();", (WEB / "page.js").read_text(encoding="utf-8"))):
        if html.count(old) != 1:
            sys.exit(f"index.html has changed: '{old}' appears {html.count(old)} times")
        html = html.replace(old, new)
    # The page asks for nsCall while it loads.
    html = html.replace("<script>", "<script>window.nsCall=()=>Promise.reject(new Error('loading'));</script>\n<script>", 1)
    (out / "index.html").write_text(html, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=WEB / "dist")
    ap.add_argument("--no-solver", action="store_true", help="keep the solver.js already there")
    a = ap.parse_args()
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if not a.no_solver:
        solver(out)
    subprocess.run([sys.executable, "-m", "pip", "download", "-q", "--no-deps", "--only-binary=:all:",
                    "-d", out, f"tomlkit=={TOMLKIT}"], check=True)
    wheel = f"tomlkit-{TOMLKIT}-py3-none-any.whl"
    js = (WEB / "python_worker.js").read_text(encoding="utf-8")
    (out / "python_worker.js").write_text(js.replace("@PYODIDE@", PYODIDE).replace("@TOMLKIT@", wheel), encoding="utf-8")
    shutil.copy(WEB / "solver_worker.js", out)
    app(out)
    page(out)
    (out / ".nojekyll").touch()
    for f in sorted(out.iterdir()):
        print(f"{f.stat().st_size / 1e6:8.2f} MB  {f.name}")


if __name__ == "__main__":
    main()
