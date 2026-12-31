"""Figures for any case, drawn from the results folder alone."""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from .case import ROOT, CaseError
from .fields import centerlines, fields, forces, frames, load, load_frame, span

sys.path.insert(0, str(ROOT / "plotters"))
import nsplot  # noqa: E402  (shared figure style and staggered-grid operators)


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


def animate(results: Path, name, start, end, fps, width, out=None):
    """GIF of a field over the saved frames: (number of frames, path)."""
    from PIL import Image
    if not 0 < fps <= 50 or not 100 <= width <= 4000:
        raise CaseError("--fps must be between 0 and 50, and --width between 100 and 4000")
    mesh, run, F = load(results)
    steps = [n for n in frames(results) if start <= n * run["dt"] <= end]
    if len(steps) < 2:
        raise CaseError(f"there are {len(steps)} saved frames in that time; see 'frame_interval' in docs/outputs.md")
    drawn = []
    for n in steps:
        found = [f for f in fields(mesh, load_frame(results, mesh, n))[1] if f["name"] == name]
        if not found:
            raise CaseError(f"there is no field '{name}'")
        drawn += found
    lo, hi = min(f["limits"][0] for f in drawn), max(f["limits"][1] for f in drawn)

    lx, ly = F.xf[-1], F.yf[-1]
    fig = plt.figure(figsize=(width / 100, width / 100 * ly / lx), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1])
    im = ax.pcolormesh(F.xf, F.yf, drawn[0]["values"], cmap=drawn[0]["cmap"], vmin=lo, vmax=hi,
                       shading="gouraud" if drawn[0]["corners"] else "flat")
    for s in mesh["solids"]:
        ax.add_patch(Rectangle(s["min"], s["max"][0] - s["min"][0], s["max"][1] - s["min"][1],
                               facecolor="#333333", zorder=3))
    ax.set(xlim=(0, lx), ylim=(0, ly))
    ax.axis("off")
    images = []
    for f in drawn:
        im.set_array(f["values"] if not f["corners"] else f["values"].ravel())
        fig.canvas.draw()
        images.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
    plt.close(fig)
    # One palette for every frame: smooth colours, no flicker, small file.
    palette = images[-1].quantize(128, method=Image.Quantize.MEDIANCUT)
    images = [i.quantize(palette=palette, dither=Image.Dither.NONE) for i in images]
    path = Path(out) if out else results / f"animation_{name}.gif"
    try:
        images[0].save(path, save_all=True, append_images=images[1:], duration=round(1000 / fps), loop=0)
    except (OSError, ValueError) as e:
        raise CaseError(f"cannot write {path}: {e}") from None
    return len(images), path
