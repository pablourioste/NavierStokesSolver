"""Figures for any case, drawn from the results folder alone."""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from .case import CASES_DIR, ROOT

sys.path.insert(0, str(ROOT / "plotters"))
import nsplot  # noqa: E402  (shared figure style and staggered-grid operators)


def _csv(path):
    with open(path) as f:
        rows = list(csv.reader(f))
    data = np.array(rows[1:], float).reshape(-1, len(rows[0]))
    return {name: data[:, k] for k, name in enumerate(rows[0])}


def _wall_speed(mesh, side):
    """Tangential wall velocity of a side; None if it has an opening."""
    here = [p for p in mesh["patches"] if p["side"] == side]
    if any(p["type"] == "outlet" for p in here):
        return None
    t = 1 if side in ("west", "east") else 0
    return next((p["velocity"][t] for p in here if p["type"] == "wall" and p["velocity"][t]), 0.0)


def _field(name, label, F, values, mesh, out, cmap, symmetric=False, corners=False, psi=None):
    lx, ly = F.xf[-1], F.yf[-1]
    width = nsplot.TEXTWIDTH if lx > 1.5 * ly else 3.6
    fig, ax = plt.subplots(figsize=(width, max(1.2, width * 0.8 * ly / lx) + 0.5))
    if symmetric:
        # Corners of solids and lids are singular: scale to the bulk of the field.
        top = np.nanpercentile(np.abs(values), 98) or 1.0
        lim = dict(vmin=-top, vmax=top)
    else:
        lim = {}
    if corners:
        im = ax.pcolormesh(F.xf, F.yf, values, cmap=cmap, shading="gouraud", rasterized=True, **lim)
    else:
        im = ax.pcolormesh(F.xf, F.yf, values, cmap=cmap, rasterized=True, **lim)
    if psi is not None and np.ptp(psi) > 0:
        ax.contour(F.xf, F.yf, psi, 18, colors="k", linewidths=0.4, linestyles="solid", alpha=0.7)
    for s in mesh["solids"]:
        ax.add_patch(Rectangle(s["min"], s["max"][0] - s["min"][0], s["max"][1] - s["min"][1],
                               facecolor="0.6", edgecolor="k", linewidth=0.6, zorder=3))
    ax.set(xlabel="$x$", ylabel="$y$", xlim=(0, lx), ylim=(0, ly))
    nsplot.plain_axes(ax)
    nsplot.colorbar(fig, im, ax, label)
    nsplot.save(fig, str(out), name)


def _reference(case_name, Re):
    """Ghia et al. columns for this Re, if the case ships them."""
    path = CASES_DIR / case_name / "ghia_reference.txt"
    if not path.exists() or Re not in (known := [100, 400, 1000, 3200, 5000, 7500, 10000]):
        return None
    tables, now = {}, None
    for line in path.read_text().splitlines():
        if line.startswith("TABLE"):
            now = tables.setdefault(line.strip(), [])
        elif line.strip() and not line.startswith("#"):
            now.append([float(v) for v in line.split()])
    k = 1 + known.index(Re)
    return [np.array(tables[t])[:, [0, k]] for t in ("TABLE_I", "TABLE_II")]


def figures(results: Path) -> Path:
    mesh = json.loads((results / "mesh.json").read_text())
    run = json.loads((results / "run.json").read_text())
    F = nsplot.load_staggered(str(results / "fields"))
    nsplot.apply_style()
    out = results / "figures"
    out.mkdir(exist_ok=True)

    solid = np.concatenate([np.full(n, v) for v, n in mesh["cell_solid_rle"]])
    solid = solid.reshape(mesh["ny"], mesh["nx"]) > 0
    hide = lambda a: np.where(solid, np.nan, a)
    psi = nsplot.stream_function(F)
    _field("speed", r"$|\mathbf{u}|$", F, hide(np.hypot(F.u_centre(), F.v_centre())), mesh, out,
           "viridis", psi=psi)
    p = hide(F.p)
    _field("pressure", "$p$", F, p - np.nanmedian(p), mesh, out, nsplot.CMAP_DIVERGING, symmetric=True)
    # An inlet with a profile has no single wall speed; zero is exact at its ends.
    w = nsplot.vorticity(F, _wall_speed(mesh, "south") or 0.0, _wall_speed(mesh, "north") or 0.0,
                         _wall_speed(mesh, "west"), _wall_speed(mesh, "east"))
    _field("vorticity", r"$\omega_z$", F, w, mesh, out, nsplot.CMAP_DIVERGING, symmetric=True, corners=True)
    if F.T is not None:
        _field("temperature", r"$\theta$", F, hide(F.T), mesh, out, nsplot.CMAP_THERMAL, psi=psi)

    for path in sorted((results / "data").glob("forces_*.csv")):
        d = _csv(path)
        if len(d["time"]) < 2:
            continue
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=(nsplot.TEXTWIDTH, 3.2))
        for ax, key, label in zip(axes, ("Cd", "Cl"), ("$C_D$", "$C_L$")):
            ax.plot(d["time"], d[key], color="k", linewidth=0.8)
            # Leave the impulsive start out of the scale.
            tail = d[key][len(d[key]) // 10:]
            # A span below 0.02 is round-off or a steady value, not a signal.
            mid, half = 0.5 * (tail.max() + tail.min()), max(0.6 * np.ptp(tail), 0.01)
            ax.set(ylabel=label, ylim=(mid - half, mid + half))
        axes[1].set_xlabel("$t$")
        nsplot.save(fig, str(out), path.stem)

    if (results / "data" / "centerline_u.csv").exists():
        u, v = _csv(results / "data" / "centerline_u.csv"), _csv(results / "data" / "centerline_v.csv")
        ref = _reference(mesh["case"], run["Re"])
        fig, (a, b) = plt.subplots(1, 2, figsize=(nsplot.TEXTWIDTH, 2.8), layout="constrained")
        a.plot(u["u"], u["y"], "k", label="computed")
        b.plot(v["x"], v["v"], "k", label="computed")
        if ref:
            a.plot(ref[0][:, 1], ref[0][:, 0], "o", mfc="none", color="tab:red", label="Ghia et al.")
            b.plot(ref[1][:, 0], ref[1][:, 1], "o", mfc="none", color="tab:red", label="Ghia et al.")
        a.set(xlabel="$u$ on the vertical mid-plane", ylabel="$y$")
        b.set(xlabel="$x$", ylabel="$v$ on the horizontal mid-plane")
        b.legend()
        nsplot.save(fig, str(out), "centerlines")
    return out
