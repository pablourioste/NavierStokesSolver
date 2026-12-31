"""Prepare run.json, launch the C++ solver and collect its results."""
from __future__ import annotations

import contextlib
import json
import math
import shutil
import signal
import subprocess
import tempfile
from pathlib import Path

import numpy as np

from . import advisor, geometry
from . import mesh as meshmod
from .case import ROOT, CaseError

SOLVER = ROOT / "build" / "nssolve"
MAX_FRAMES = 1000


def config(case, mesh) -> dict:
    """Contents of run.json."""
    p, t = case.physics, case.time
    if t.dt is None:
        x, y = np.array(mesh["x_faces"]), np.array(mesh["y_faces"])
        dt = advisor.time_step(case, np.diff(x), np.diff(y), geometry.mask(case, x, y) == 0)["dt"]
    else:
        dt = t.dt
    steps = [t.max_steps] if t.max_steps else []
    if t.t_end:
        steps.append(math.ceil(t.t_end / dt * (1 - 1e-12)))
    if not steps:
        raise CaseError("[time]: give 't_end' or 'max_steps'")
    f = case.frames
    if f.interval and (min(steps) * dt - f.start) / f.interval > MAX_FRAMES:
        raise CaseError(f"[output]: 'frame_interval' would save more than {MAX_FRAMES} frames")
    # Fluid starts, and has no buoyancy, at the temperature it enters with.
    inlet = next((b.temperature for b in case.boundaries if b.type == "inlet"), None)
    return {
        "format": "nsflow-run", "version": 1,
        "nu": p.nu, "density": p.density, "velocity": p.velocity, "length": p.length,
        "energy": p.energy, "Re": p.Re, "Ra": p.Ra, "Pr": p.Pr,
        "alpha": p.alpha, "buoyancy": p.buoyancy,
        "initial_temperature": 0.5 if inlet is None else inlet,
        "reference_temperature": inlet or 0.0,
        "original_scheme": False,       # True only to reproduce the original code
        "dt": dt, "max_steps": min(steps), "steady_tol": t.steady_tol,
        "pressure_solver": "mic", "pressure_iteration_cap": 0,
        "monitors": case.monitors,
        "max_frames": MAX_FRAMES if f.interval else f.count,
        "frame_interval": f.interval or 0.0, "frame_start": f.start}


def require_solver():
    if not SOLVER.exists():
        raise CaseError(f"{SOLVER.relative_to(ROOT)} not found; build it first: ./ns build")


def _launch(jobs, quiet=False) -> list[int]:
    """Run the solver on (folder, out) pairs at the same time; only the last one prints."""
    require_solver()
    procs = [subprocess.Popen([SOLVER, folder, out],
                              stdout=subprocess.DEVNULL if quiet or k + 1 < len(jobs) else None)
             for k, (folder, out) in enumerate(jobs)]
    # Ctrl+C reaches the solvers too: they stop, write their results and we wait.
    old = signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        return [p.wait() for p in procs]
    finally:
        signal.signal(signal.SIGINT, old)


def load_mesh(case, folder: Path) -> dict:
    path = folder / "mesh.json"
    if not path.exists():
        raise CaseError(f"no mesh in {folder}; run: ns mesh {case.name}")
    mesh = json.loads(path.read_text())
    if mesh.get("case_hash") != case.mesh_hash():
        raise CaseError(f"the case changed after it was meshed; run: ns mesh {case.name}")
    return mesh


def is_current(case, results: Path) -> bool:
    """Whether the results belong to the case and settings as they are now."""
    mesh = json.loads((results / "mesh.json").read_text())
    run = json.loads((results / "run.json").read_text())
    now = config(case, mesh)
    # Settings added to run.json later on do not count.
    return mesh.get("case_hash") == case.mesh_hash() and all(now.get(k) == v for k, v in run.items())


def solve(case, folder: Path, force=False) -> dict:
    """Run the solver. Finished results replace old ones only when complete."""
    mesh = load_mesh(case, folder)
    if (folder / "results").exists() and not force:
        raise CaseError(f"{folder / 'results'} already has results; add --force to replace them")
    return solve_all(case, [(folder, config(case, mesh))])[0]


@contextlib.contextmanager
def _claim(folder: Path):
    """Keep two runs, from any terminal or viewer, out of the same folder."""
    import fcntl                      # missing in the browser version
    with open(folder / ".lock", "w") as f:
        try:
            fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise CaseError(f"another run is using {folder}") from None
        yield


def solve_all(case, jobs, launch=None) -> list[dict]:
    """Run (folder, settings) pairs, each on the mesh.json of its folder.

    launch(pairs) starts the solver and returns the exit codes.
    """
    with contextlib.ExitStack() as claims:
        for folder, _ in jobs:
            claims.enter_context(_claim(folder))
        return _solve_all(case, jobs, launch or _launch)


def _solve_all(case, jobs, launch):
    partials = [prepare(case, folder, settings) for folder, settings in jobs]
    problems = []
    for code, partial, (_, settings) in zip(launch([(p, p) for p in partials]), partials, jobs):
        problems += failure(code, partial, settings)
    if problems:
        raise CaseError(problems)
    return [finish(folder) for folder, _ in jobs]


def prepare(case, folder: Path, settings) -> Path:
    """New folder for a run, with the exact inputs it uses."""
    partial = folder / "results.partial"
    meshmod.write_text(folder / "run.json", json.dumps(settings, indent=1))
    shutil.rmtree(partial, ignore_errors=True)
    partial.mkdir()
    for name in ("mesh.json", "run.json"):
        shutil.copyfile(folder / name, partial / name)
    shutil.copyfile(case.path, partial / "case.toml")
    return partial


def failure(code, partial, settings) -> list[str]:
    if code == 3:
        return [f"diverged with dt = {settings['dt']:g}; see {partial}",
                "try dt = \"auto\" or a smaller dt"]
    return [f"the solver stopped with code {code}; partial output in {partial}"] if code else []


def finish(folder: Path) -> dict:
    """Put a completed run in the place of the old results."""
    results = folder / "results"
    if results.exists():
        shutil.rmtree(results)
    (folder / "results.partial").rename(results)
    return json.loads((results / "summary.json").read_text())


def time_run(mesh, settings) -> float:
    """Seconds for the whole run, extrapolated from a short one."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "mesh.json").write_text(json.dumps(mesh))
        short = {**settings, "max_steps": min(settings["max_steps"], 60), "steady_tol": 0.0,
                 "monitors": [], "max_frames": 0}
        (tmp / "run.json").write_text(json.dumps(short))
        if code := _launch([(tmp, tmp / "out")], quiet=True)[0]:
            raise CaseError(f"the timing run failed with code {code}")
        per_step = json.loads((tmp / "out" / "summary.json").read_text())["seconds_per_step"]
    return per_step * settings["max_steps"]


def estimate(case, folder: Path) -> dict:
    settings = config(case, load_mesh(case, folder))
    seconds, steps = time_run(load_mesh(case, folder), settings), settings["max_steps"]
    return {"seconds_per_step": seconds / steps, "steps": steps, "seconds": seconds}
