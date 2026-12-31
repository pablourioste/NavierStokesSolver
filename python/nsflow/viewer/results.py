"""Results of a case in a compact form for the page."""
from __future__ import annotations

import base64
import dataclasses
import json

import numpy as np

from .. import mesh as meshmod
from .. import run as runmod
from ..case import LEVELS, ROOT, CaseError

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


def _plots(post, results, mesh, run):
    names = {"Cd": "Drag coefficient", "Cl": "Lift coefficient"}
    for solid, time, c in post.forces(results):
        for key, y in c.items():
            px, py = _thin(time, y)
            yield {"title": f"{names[key]}, {solid}", "xlabel": "t", "x": px, "y": py,
                   "ylim": post.span(y)}
    if lines := post.centerlines(results, mesh, run):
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


def payload(case, label) -> dict:
    if label not in [r["label"] for r in available(case)]:
        raise CaseError(f"no results for '{label}'")
    from .. import post             # matplotlib is slow to load: only when needed
    from matplotlib import colormaps
    results = _folder(case, label)
    summary = json.loads((results / "summary.json").read_text())
    try:
        mesh, run, F = post.load(results)
        psi, fields = post.fields(mesh, F)
        plots = list(_plots(post, results, mesh, run))
    except (OSError, ValueError, KeyError) as e:
        raise CaseError(f"cannot read {results}: {e}") from None
    return {
        "label": label, "current": _is_current(case, label), "summary": summary,
        "folder": str(results.relative_to(ROOT)) if results.is_relative_to(ROOT) else str(results),
        "steady_tol": run["steady_tol"], "Re": run["Re"], "Ra": run["Ra"],
        "x_faces": mesh["x_faces"], "y_faces": mesh["y_faces"],
        "solids": [{k: s[k] for k in ("name", "min", "max")} for s in mesh["solids"]],
        "psi": _pack(psi),
        "fields": [{"name": f["name"], "limits": f["limits"], "corners": f["corners"],
                    "streamlines": f["streamlines"], "data": _pack(f["values"]),
                    "colors": [[round(255 * c) for c in colormaps[f["cmap"]](t)[:3]]
                               for t in np.linspace(0, 1, 64)]} for f in fields],
        "plots": plots}
