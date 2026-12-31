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


def _side_speed(mesh, F, side):
    """Tangential velocity at the grid nodes of a side.

    Walls and inlets impose it; outlets and symmetry keep the value next to them.
    """
    vertical = side in ("west", "east")
    f, t = (F.yf, 1) if vertical else (F.xf, 0)
    inner = {"west": F.v[:, 0], "east": F.v[:, -1], "south": F.u[0], "north": F.u[-1]}[side]
    face = np.zeros(len(f) - 1)                 # faces covered by solids stay at 0
    for p in mesh["patches"]:
        if p["side"] != side:
            continue
        k = slice(p["first"], p["last"])
        if p["type"] in ("outlet", "symmetry"):
            face[k] = np.nan
        elif p["profile"] == "parabolic":
            s = 0.5 * (f[:-1] + f[1:])[k]
            face[k] = p["velocity"][t] * 4 * (s - p["lo"]) * (p["hi"] - s) / (p["hi"] - p["lo"]) ** 2
        else:
            face[k] = p["velocity"][t]
    a, b = np.append(face[:1], face), np.append(face, face[-1:])
    a, b = np.where(np.isnan(a), b, a), np.where(np.isnan(b), a, b)
    node = 0.5 * (a + b)
    node = np.where(np.isnan(node), inner, node)
    return node[:, None] if vertical else node[None, :]


def _field(f, F, mesh, out, psi):
    lx, ly = F.xf[-1], F.yf[-1]
    width = nsplot.TEXTWIDTH if lx > 1.5 * ly else 3.6
    fig, ax = plt.subplots(figsize=(width, max(1.2, width * 0.8 * ly / lx) + 0.5))
    lim = dict(vmin=f["limits"][0], vmax=f["limits"][1])
    if f["corners"]:
        im = ax.pcolormesh(F.xf, F.yf, f["values"], cmap=f["cmap"], shading="gouraud", rasterized=True, **lim)
    else:
        im = ax.pcolormesh(F.xf, F.yf, f["values"], cmap=f["cmap"], rasterized=True, **lim)
    if f["streamlines"] and np.ptp(psi) > 0:
        ax.contour(F.xf, F.yf, psi, 18, colors="k", linewidths=0.4, linestyles="solid", alpha=0.7)
    for s in mesh["solids"]:
        ax.add_patch(Rectangle(s["min"], s["max"][0] - s["min"][0], s["max"][1] - s["min"][1],
                               facecolor="0.6", edgecolor="k", linewidth=0.6, zorder=3))
    ax.set(xlabel="$x$", ylabel="$y$", xlim=(0, lx), ylim=(0, ly))
    nsplot.plain_axes(ax)
    nsplot.colorbar(fig, im, ax, f["label"])
    nsplot.save(fig, str(out), f["name"])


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


def load(results: Path):
    """Inputs and staggered fields of a results folder: mesh, run, F."""
    return (json.loads((results / "mesh.json").read_text()),
            json.loads((results / "run.json").read_text()),
            nsplot.load_staggered(str(results / "fields")))


def fields(mesh, F):
    """Stream function and the drawable fields: values, colours and limits."""
    solid = np.concatenate([np.full(n, v) for v, n in mesh["cell_solid_rle"]])
    solid = solid.reshape(mesh["ny"], mesh["nx"]) > 0

    def field(name, label, values, cmap, symmetric=False, corners=False, streamlines=False):
        if not corners:
            values = np.where(solid, np.nan, values)
        if symmetric:
            # Corners of solids and lids are singular: scale to the bulk of the field.
            top = float(np.nanpercentile(np.abs(values), 98)) or 1.0
            limits = [-top, top]
        else:
            limits = [float(np.nanmin(values)), float(np.nanmax(values))]
        return dict(name=name, label=label, values=values, cmap=cmap, limits=limits,
                    corners=corners, streamlines=streamlines)

    speed = field("speed", r"$|\mathbf{u}|$", np.hypot(F.u_centre(), F.v_centre()), "viridis", streamlines=True)
    speed["limits"][0] = 0.0
    w = nsplot.vorticity(F, *(_side_speed(mesh, F, s) for s in ("south", "north", "west", "east")))
    out = [
        speed,
        field("pressure", "$p$", F.p - np.median(F.p[~solid]), nsplot.CMAP_DIVERGING, symmetric=True),
        field("vorticity", r"$\omega_z$", w, nsplot.CMAP_DIVERGING, symmetric=True, corners=True)]
    if F.T is not None:
        out.append(field("temperature", r"$\theta$", F.T, nsplot.CMAP_THERMAL, streamlines=True))
    return nsplot.stream_function(F), out


def span(values):
    """Vertical range of a force plot."""
    # Leave the impulsive start out of the scale.
    tail = values[len(values) // 10:]
    # A span below 0.02 is round-off or a steady value, not a signal.
    mid, half = 0.5 * (tail.max() + tail.min()), max(0.6 * np.ptp(tail), 0.01)
    return float(mid - half), float(mid + half)


def forces(results: Path):
    """(solid, time, {"Cd": values, "Cl": values}) for every force record worth drawing."""
    for path in sorted((results / "data").glob("forces_*.csv")):
        d = _csv(path)
        if len(d["time"]) >= 2:
            yield path.stem.removeprefix("forces_"), d["time"], {k: d[k] for k in ("Cd", "Cl")}


def centerlines(results: Path, mesh, run):
    """Mid-plane profiles (y, u), (x, v) and Ghia's points for them, or None."""
    if not (results / "data" / "centerline_u.csv").exists():
        return None
    u, v = _csv(results / "data" / "centerline_u.csv"), _csv(results / "data" / "centerline_v.csv")
    return (u["y"], u["u"]), (v["x"], v["v"]), _reference(mesh["case"], run["Re"])


def figures(results: Path) -> Path:
    mesh, run, F = load(results)
    nsplot.apply_style()
    out = results / "figures"
    out.mkdir(exist_ok=True)

    psi, drawn = fields(mesh, F)
    for f in drawn:
        _field(f, F, mesh, out, psi)

    for solid, time, c in forces(results):
        fig, axes = plt.subplots(2, 1, sharex=True, figsize=(nsplot.TEXTWIDTH, 3.2))
        for ax, key, label in zip(axes, ("Cd", "Cl"), ("$C_D$", "$C_L$")):
            ax.plot(time, c[key], color="k", linewidth=0.8)
            ax.set(ylabel=label, ylim=span(c[key]))
        axes[1].set_xlabel("$t$")
        nsplot.save(fig, str(out), f"forces_{solid}")

    if lines := centerlines(results, mesh, run):
        (y, u), (x, v), ref = lines
        fig, (a, b) = plt.subplots(1, 2, figsize=(nsplot.TEXTWIDTH, 2.8), layout="constrained")
        a.plot(u, y, "k", label="computed")
        b.plot(x, v, "k", label="computed")
        if ref:
            a.plot(ref[0][:, 1], ref[0][:, 0], "o", mfc="none", color="tab:red", label="Ghia et al.")
            b.plot(ref[1][:, 0], ref[1][:, 1], "o", mfc="none", color="tab:red", label="Ghia et al.")
        a.set(xlabel="$u$ on the vertical mid-plane", ylabel="$y$")
        b.set(xlabel="$x$", ylabel="$v$ on the horizontal mid-plane")
        b.legend()
        nsplot.save(fig, str(out), "centerlines")
    return out
