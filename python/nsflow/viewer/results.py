"""Results of a case in a compact form for the page."""
from __future__ import annotations

import base64
import dataclasses
import json

import numpy as np

from .. import fields as fld
from .. import mesh as meshmod
from .. import run as runmod
from ..case import LEVELS, ROOT, CaseError
from .colors import MAPS

MAX_POINTS = 1500


def _folder(case, label):
    return meshmod.run_dir(case, label) / "results"


def _is_current(case, label):
    if case.mesh.mode == "auto" and label in LEVELS:
        case = dataclasses.replace(case, mesh=dataclasses.replace(case.mesh, level=label))
    elif label != meshmod.default_label(case):
        return False
    try:
        return runmod.is_current(case, _folder(case, label))
    except (OSError, ValueError, CaseError):
        return False


def available(case) -> list[dict]:
    """Finished runs of the case, one per level, and whether they match it."""
    base = meshmod.run_dir(case).parent
    labels = sorted(p.parent.parent.name for p in base.glob("*/results/summary.json"))
    return [{"label": k, "current": _is_current(case, k)} for k in labels]


def _results(case, label):
    if label not in [r["label"] for r in available(case)]:
        raise CaseError(f"no results for '{label}'")
    return _folder(case, label)


def _pack(a):
    return base64.b64encode(np.asarray(a, "<f4").tobytes()).decode()


def _thin(x, y):
    """Fewer points for the screen, keeping the extremes of every stretch."""
    n = len(x)
    if n <= MAX_POINTS:
        return x.tolist(), y.tolist()
    keep = {0, n - 1}
    for part in np.array_split(np.arange(n), MAX_POINTS // 2):
        keep.update((int(part[np.argmin(y[part])]), int(part[np.argmax(y[part])])))
    k = sorted(keep)
    return x[k].tolist(), y[k].tolist()


def _plots(results, mesh, run):
    names = {"Cd": "Drag coefficient", "Cl": "Lift coefficient"}
    for solid, time, c in fld.forces(results):
        for key, y in c.items():
            px, py = _thin(time, y)
            yield {"title": f"{names[key]}, {solid}", "xlabel": "t", "x": px, "y": py,
                   "ylim": fld.span(y)}
    if lines := fld.centerlines(results, mesh, run):
        (y, u), (x, v), ref = lines
        out = [{"title": "u on the vertical mid-plane", "xlabel": "u", "ylabel": "y",
                "x": u.tolist(), "y": y.tolist()},
               {"title": "v on the horizontal mid-plane", "xlabel": "x", "ylabel": "v",
                "x": x.tolist(), "y": v.tolist()}]
        if ref:
            out[0]["points"] = ref[0][:, ::-1].tolist()
            out[1]["points"] = ref[1].tolist()
            for p in out:
                p["points_name"] = "Ghia et al. (1982)"
        yield from out


def _view(mesh, F) -> dict:
    """Everything needed to draw one instant."""
    psi, fields = fld.fields(mesh, F)
    return {
        "x_faces": mesh["x_faces"], "y_faces": mesh["y_faces"],
        "solids": [{k: s[k] for k in ("name", "min", "max")} for s in mesh["solids"]],
        "psi": _pack(psi),
        "fields": [{"name": f["name"], "limits": f["limits"], "corners": f["corners"],
                    "data": _pack(f["values"]),
                    "colors": [[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in MAPS[f["cmap"]]]}
                   for f in fields]}


def _limits(results, mesh, steps, view):
    """Colour limits that suit the whole animation, not only its last instant."""
    # The impulsive start would hide the rest, so its first tenth is left out.
    late = steps[len(steps) // 10 + 1:]
    for step in late[::max(len(late) // 8, 1)]:
        for f, g in zip(view["fields"], fld.fields(mesh, fld.load_frame(results, mesh, step))[1]):
            f["limits"] = [min(f["limits"][0], g["limits"][0]), max(f["limits"][1], g["limits"][1])]


def payload(case, label) -> dict:
    results = _results(case, label)
    try:
        summary = json.loads((results / "summary.json").read_text())
        mesh, run, F = fld.load(results)
        view = _view(mesh, F)
        plots = list(_plots(results, mesh, run))
        steps = [k for k in fld.frames(results) if k < summary["steps"]]
        _limits(results, mesh, steps, view)
    except (OSError, ValueError, KeyError) as e:
        raise CaseError(f"cannot read {results}: {e}") from None
    return {
        **view, "label": label, "current": _is_current(case, label), "summary": summary,
        "folder": str(results.relative_to(ROOT)) if results.is_relative_to(ROOT) else str(results),
        "steady_tol": run["steady_tol"], "Re": run["Re"], "Ra": run["Ra"], "plots": plots,
        "frames": [{"step": k, "time": k * run["dt"]} for k in steps]}


def frame(case, label, step, field) -> dict:
    """One field and the stream function at a saved instant."""
    results = _results(case, label)
    if not step.isdigit() or int(step) not in fld.frames(results):
        raise CaseError(f"there is no frame '{step}'")
    mesh = json.loads((results / "mesh.json").read_text())
    psi, fields = fld.fields(mesh, fld.load_frame(results, mesh, int(step)))
    found = [f for f in fields if f["name"] == field]
    if not found:
        raise CaseError(f"there is no field '{field}'")
    return {"step": int(step), "psi": _pack(psi), "data": _pack(found[0]["values"])}


def live(folder) -> dict:
    """The newest frame of the run in progress."""
    partial = folder / "results.partial" if folder else None
    steps = fld.frames(partial) if partial else []
    if not steps:
        raise CaseError("no frame yet")
    mesh = json.loads((partial / "mesh.json").read_text())
    dt = json.loads((partial / "run.json").read_text())["dt"]
    # The solver may drop a frame while this one is being read.
    F = fld.load_frame(partial, mesh, steps[-1])
    return {**_view(mesh, F), "step": steps[-1], "time": steps[-1] * dt}
