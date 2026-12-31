"""Prepare run.json, launch the C++ solver and collect its results."""
from __future__ import annotations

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


def unsupported(case) -> list[str]:
    """What the solver cannot represent yet. It would silently get it wrong."""
    out = []
    p = case.physics
    for b in case.boundaries:
        if b.type == "symmetry":
            out.append(f"boundary '{b.name}': symmetry")
        if b.type in ("inlet", "outlet") and b.side in ("south", "north"):
            out.append(f"boundary '{b.name}': inlets and outlets only work on the west and east sides")
        if b.type == "inlet" and b.velocity[geometry.axis_of(b.side)] != 0:
            out.append(f"inlet '{b.name}': velocity not perpendicular to the side")
        if p.energy and b.type in ("inlet", "outlet"):
            out.append(f"boundary '{b.name}': openings together with the energy equation")
    for side in ("west", "east", "south", "north"):
        here = [b for b in case.boundaries if b.side == side]
        t = geometry.axis_of(side)
        if len({b.velocity[t] if b.type == "wall" else 0.0 for b in here}) > 1:
            out.append(f"side {side}: wall velocity that changes along the side")
        if p.energy and len({b.temperature for b in here}) > 1:
            out.append(f"side {side}: temperature that changes along the side")
    if p.energy and case.solids:
        out.append("solids together with the energy equation")
    return out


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
    return {
        "format": "nsflow-run", "version": 1,
        "nu": p.nu, "density": p.density, "velocity": p.velocity, "length": p.length,
        "energy": p.energy, "Re": p.Re, "Ra": p.Ra, "Pr": p.Pr,
        "dt": dt, "max_steps": min(steps), "steady_tol": t.steady_tol,
        "pressure_solver": "mic", "pressure_iteration_cap": 0,
        "monitors": case.monitors}


def _launch(folder: Path, out: Path, quiet=False) -> int:
    if not SOLVER.exists():
        raise CaseError(f"{SOLVER.relative_to(ROOT)} not found; build it first: bash run.sh build")
    proc = subprocess.Popen([SOLVER, folder, out],
                            stdout=subprocess.DEVNULL if quiet else None)
    # Ctrl+C reaches the solver too: it stops, writes its results and we wait.
    old = signal.signal(signal.SIGINT, signal.SIG_IGN)
    try:
        return proc.wait()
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


def solve(case, folder: Path, force=False) -> dict:
    """Run the solver. Finished results replace old ones only when complete."""
    mesh = load_mesh(case, folder)
    if bad := unsupported(case):
        raise CaseError([f"not supported by the solver yet: {b}" for b in bad])
    results, partial = folder / "results", folder / "results.partial"
    if results.exists() and not force:
        raise CaseError(f"{results} already has results; add --force to replace them")
    settings = config(case, mesh)
    meshmod.write_text(folder / "run.json", json.dumps(settings, indent=1))
    shutil.rmtree(partial, ignore_errors=True)
    partial.mkdir()
    # The results keep the exact inputs they came from.
    for name in ("mesh.json", "run.json"):
        shutil.copyfile(folder / name, partial / name)
    shutil.copyfile(case.path, partial / "case.toml")
    code = _launch(partial, partial)
    if code == 3:
        raise CaseError([f"diverged with dt = {settings['dt']:g}; see {partial}",
                         "try dt = \"auto\" or a smaller dt"])
    if code:
        raise CaseError(f"the solver stopped with code {code}; partial output in {partial}")
    if results.exists():
        shutil.rmtree(results)
    partial.rename(results)
    return json.loads((results / "summary.json").read_text())


def estimate(case, folder: Path) -> dict:
    """Time a short run and extrapolate to the whole one."""
    mesh = load_mesh(case, folder)
    if bad := unsupported(case):
        raise CaseError([f"not supported by the solver yet: {b}" for b in bad])
    settings = config(case, mesh)
    total = settings["max_steps"]
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        shutil.copyfile(folder / "mesh.json", tmp / "mesh.json")
        short = {**settings, "max_steps": min(total, 60), "steady_tol": 0.0, "monitors": []}
        (tmp / "run.json").write_text(json.dumps(short))
        if code := _launch(tmp, tmp / "out", quiet=True):
            raise CaseError(f"the timing run failed with code {code}")
        per_step = json.loads((tmp / "out" / "summary.json").read_text())["seconds_per_step"]
    return {"seconds_per_step": per_step, "steps": total, "seconds": per_step * total}
