"""Grid study: the same case on three similar grids, with observed order and GCI.

Procedure of Celik et al., J. Fluids Eng. 130 (2008) 078001. The case's own grid
is the middle one. The other two resample its cell-size distribution, so all
three stretch in the same way and only the cell size changes.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from . import geometry
from . import mesh as meshmod
from . import run as runmod
from .case import CaseError

RATIO = 1.5
NAMES = ("coarse", "base", "fine")
SAFETY = 1.25                 # usual factor for studies with three grids
THEORY = 2.0                  # formal order of the scheme


def similar(faces, lines, factor) -> np.ndarray:
    """Same grid with 'factor' times as many cells between the mandatory lines."""
    faces = np.asarray(faces)
    cuts = np.searchsorted(faces, lines)
    out = [faces[:1]]
    for a, b in zip(cuts, cuts[1:]):
        n = max(int(round((b - a) * factor)), 2)
        s, at = np.arange(b - a + 1), np.linspace(0, b - a, n + 1)
        new = PchipInterpolator(s, faces[a:b + 1])(at)
        new[-1] = faces[b]
        out.append(new[1:])
    return np.concatenate(out)


def grids(case) -> list[dict]:
    base = meshmod.build(case)
    out = []
    for f in (1 / RATIO, 1.0, RATIO):
        x, y = ((base[k] if f == 1.0 else similar(base[k], geometry.lines(case, a), f))
                for a, k in enumerate(("x_faces", "y_faces")))
        out.append(meshmod.assemble(case, np.asarray(x), np.asarray(y)))
    return out


def with_common_time(case, base) -> object:
    """Every grid runs to the same time, each with a stable step."""
    case = copy.deepcopy(case)
    t = case.time
    settings = runmod.config(case, base)
    t.t_end, t.max_steps = settings["max_steps"] * settings["dt"], None
    return case


def settings_for(case, mesh) -> dict:
    fixed, case = case.time.dt, copy.deepcopy(case)
    case.time.dt = None
    auto = runmod.config(case, mesh)
    if fixed is None or fixed >= auto["dt"]:
        return auto
    case.time.dt = fixed
    return runmod.config(case, mesh)


def cell_size(case, mesh) -> float:
    x, y = np.array(mesh["x_faces"]), np.array(mesh["y_faces"])
    fluid = geometry.mask(case, x, y) == 0
    return math.sqrt((np.outer(np.diff(y), np.diff(x))[fluid]).sum() / fluid.sum())


# ---- quantities compared between grids --------------------------------------
def _peak(s, f, sign) -> float | None:
    """Extreme value of a sampled profile, with a parabola through the top.

    None if it lies at the end of the profile: next to a moving wall it would
    only tell how close the first node is.
    """
    k = int(np.argmax(sign * f))
    if not 0 < k < len(f) - 1:
        return None
    c = np.polyfit(s[k - 1:k + 2] - s[k], f[k - 1:k + 2], 2)
    return float(c[2] - c[1] ** 2 / (4 * c[0])) if c[0] else float(f[k])


def _at(pos, f, where):
    """Linear interpolation of the columns of f at one position."""
    k = min(max(int(np.searchsorted(pos, where)), 1), len(pos) - 1)
    w = (where - pos[k - 1]) / (pos[k] - pos[k - 1])
    return (1 - w) * f[:, k - 1] + w * f[:, k]


def quantities(results: Path, monitors) -> dict[str, float]:
    from .fields import _csv
    from .staggered import load_staggered
    summary = json.loads((results / "summary.json").read_text())
    F = load_staggered(str(results / "fields"))
    area = np.outer(np.diff(F.yf), np.diff(F.xf))
    out = {"kinetic energy": float((0.5 * (F.u_centre() ** 2 + F.v_centre() ** 2) * area).sum()
                                   / area.sum())}
    if {"centerlines", "nusselt"} & set(monitors):
        u, v = _at(F.xf, F.u, F.xf[-1] / 2), _at(F.yf, F.v.T, F.yf[-1] / 2)
        out |= {"u_max mid-plane": _peak(F.yc, u, 1), "u_min mid-plane": _peak(F.yc, u, -1),
                "v_max mid-plane": _peak(F.xc, v, 1), "v_min mid-plane": _peak(F.xc, v, -1)}
        out = {k: v for k, v in out.items() if v is not None}
    for name, values in summary["monitors"].items():
        if name == "nusselt":
            out |= {k: v for k, v in values.items() if k.startswith("Nu_")}
        elif name.startswith("forces:"):
            solid = name.partition(":")[2]
            d = _csv(results / "data" / f"forces_{solid}.csv")
            half = slice(len(d["time"]) // 2, None)
            t = d["time"][half]
            if summary["status"] == "steady" or len(t) < 3:
                out |= {f"Cd {solid}": float(d["Cd"][-1]), f"Cl {solid}": float(d["Cl"][-1])}
            else:
                mean = lambda f: float(np.trapezoid(f, t) / (t[-1] - t[0]))
                cl = d["Cl"][half]
                out |= {f"Cd mean {solid}": mean(d["Cd"][half]),
                        f"Cl rms {solid}": math.sqrt(mean((cl - mean(cl)) ** 2))}
            if values.get("St") is not None:
                out[f"St {solid}"] = values["St"]
    return out


# ---- order and uncertainty ---------------------------------------------------
def analyse(f, h) -> dict:
    """f and h from coarse to fine. Errors are relative to the fine value."""
    f3, f2, f1 = f
    r32, r21 = h[0] / h[1], h[1] / h[2]
    e32, e21 = f3 - f2, f2 - f1
    scale = max(map(abs, f))
    spread = (max(f) - min(f)) / abs(f1) if f1 else math.inf
    out = {"values": list(f), "order": None, "extrapolated": None, "gci": None, "spread": spread}
    if scale < 1e-6 or max(abs(e32), abs(e21)) < 1e-7 * scale:
        return {**out, "verdict": "same" if scale >= 1e-6 else "zero"}
    if e21 == 0 or e32 / e21 <= 0:
        return {**out, "verdict": "oscillating"}

    # p solves e32 / e21 = r21^p (r32^p - 1) / (r21^p - 1), which grows with p.
    ratio = lambda p: r21 ** p * (r32 ** p - 1) / (r21 ** p - 1)
    lo, hi = 0.05, 12.0
    if not ratio(lo) < e32 / e21 < ratio(hi):
        return {**out, "verdict": "diverging" if e32 / e21 <= ratio(lo) else "irregular"}
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if ratio(mid) < e32 / e21 else (lo, mid)
    p = 0.5 * (lo + hi)
    out["order"] = p
    if p < 0.5:
        return {**out, "verdict": "slow"}
    # An order above the formal one is luck: it must not shrink the uncertainty.
    q = min(p, THEORY)
    out["extrapolated"] = f1 + (f1 - f2) / (r21 ** q - 1)
    out["gci"] = SAFETY * abs(e21 / f1) / (r21 ** q - 1) if f1 else math.inf
    return {**out, "verdict": "converging"}


NOTES = {"zero": "zero on every grid", "same": "does not change with the grid",
         "oscillating": "goes up and down with refinement: no order",
         "diverging": "changes more on the fine grids: refine further",
         "slow": "converges too slowly to extrapolate: refine further",
         "irregular": "too irregular for an order"}


def study(case, folder: Path, force=False, estimate=False) -> dict:
    meshes = grids(case)
    timed = with_common_time(case, meshes[1])
    settings = [settings_for(timed, m) for m in meshes]
    if estimate:
        each = [runmod.time_run(m, s) for m, s in zip(meshes, settings)]
        return {"seconds": max(each)}
    if (folder / "study.json").exists() and not force:
        raise CaseError(f"{folder} already has a study; add --force to replace it")
    jobs = []
    for name, m, s in zip(NAMES, meshes, settings):
        sub = folder / name
        meshmod.save(case, m, meshmod.report(case, m), sub)
        jobs.append((sub, {**s, "max_frames": 0}))
    summaries = runmod.solve_all(case, jobs)
    h = [cell_size(case, m) for m in meshes]
    found = [quantities(sub / "results", case.monitors) for sub, _ in jobs]
    common = [k for k in found[2] if all(k in f for f in found)]
    out = {"format": "nsflow-study", "version": 1, "case": case.name, "h": h,
           "grids": [{"name": n, "nx": m["nx"], "ny": m["ny"], "dt": s["dt"], "status": r["status"],
                      "change_rate": r["change_rate"], "time": r["time"], "seconds": r["seconds"]}
                     for n, m, s, r in zip(NAMES, meshes, settings, summaries)],
           "quantities": {k: analyse([f[k] for f in found], h) for k in common}}
    meshmod.write_text(folder / "study.json", json.dumps(out, indent=1))
    _figure(out, folder)
    return out


def _figure(out, folder):
    from .post import nsplot, plt
    shown = {k: q for k, q in out["quantities"].items() if q["verdict"] != "zero"}
    if not shown:
        return
    nsplot.apply_style()
    cols = min(3, len(shown))
    rows = math.ceil(len(shown) / cols)
    fig, axes = plt.subplots(rows, cols, squeeze=False, layout="constrained",
                             figsize=(nsplot.TEXTWIDTH, 1.9 * rows))
    h = np.array(out["h"])
    for ax, (name, q) in zip(axes.flat, shown.items()):
        ax.plot(h, q["values"], "ko-", markersize=4, linewidth=0.8)
        if q["extrapolated"] is not None:
            ax.errorbar([h[2]], [q["values"][2]], yerr=[q["gci"] * abs(q["values"][2])],
                        color="tab:red", capsize=3, linewidth=1)
            ax.plot(0, q["extrapolated"], "o", mfc="none", color="tab:red")
        ax.set(title=name.replace("_", " "), xlim=(-0.05 * h[0], 1.08 * h[0]))
        ax.ticklabel_format(useOffset=False)
    for ax in axes.flat[len(shown):]:
        ax.set_visible(False)
    fig.supxlabel("mean cell size $h$", fontsize="medium")
    nsplot.save(fig, str(folder), "study")
