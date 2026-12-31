"""Mesh quality report: numbers, verdicts and what to do about them."""
from __future__ import annotations

import numpy as np

from . import advisor, geometry


def _ratio(w):
    r = w[1:] / w[:-1]
    return np.maximum(r, 1.0 / r)


def report(case, x, y) -> dict:
    items = []

    def add(key, status, text, advice=""):
        items.append({"key": key, "status": status, "text": text, "advice": advice})

    def grade(value, warn, error):
        return "error" if value > error else "warning" if value > warn else "ok"

    dx, dy = np.diff(x), np.diff(y)
    fluid = geometry.mask(case, x, y) == 0
    n_fluid = int(fluid.sum())
    t = advisor.targets(case)
    auto = case.mesh.mode == "auto"

    for name, f in (("x", x), ("y", y)):
        w = np.diff(f)
        if len(w) < 2:
            continue
        r = _ratio(w)
        k = int(r.argmax())
        add(f"growth_{name}", grade(r[k], 1.2 + 1e-9, 1.5),
            f"largest size jump in {name}: {r[k]:.2f} at {name} = {f[k + 1]:.4g}",
            "" if r[k] <= 1.2 + 1e-9 else
            "balance the zones on both sides of that line, or use mode = \"auto\"")

    hx, hy = np.meshgrid(dx, dy)
    aspect = np.maximum(hx / hy, hy / hx)[fluid].max()
    add("aspect", grade(aspect, 25, 200), f"largest aspect ratio: {aspect:.1f}",
        "" if aspect <= 25 else "lower h_max; the pressure solver converges slowly on thin cells")

    # Wall-adjacent cell measured normal to each wall.
    solid, domain = _wall_cells(case, dx, dy, fluid)
    for key, where, h, layer in (("layer_solid", "on the solids", solid, t.layer_solid),
                                 ("layer_domain", "on the domain walls", domain, t.layer_domain)):
        if h is None:
            continue
        cells = layer / h
        good = cells >= 2 - 1e-9
        add(key, "ok" if good else "warning" if cells >= 0.75 else "error",
            f"cells across the layer scale {where} ({layer:.3g}): {cells:.1f}",
            "" if good else f"use wall cells of about {layer / 3:.2g} (h_wall) or a finer level")

    need, few = advisor.GAP["coarse"], None
    for axis, f in ((0, x), (1, y)):
        for lo, hi in geometry.passages(case, axis):
            n = int(((f[:-1] >= lo) & (f[1:] <= hi)).sum())
            if few is None or n < few[0]:
                few = (n, "xy"[axis], lo, hi)
    if few:
        n, ax, lo, hi = few
        add("gap", "ok" if n >= need else "warning" if n >= 5 else "error",
            f"fewest cells in a passage: {n} ({ax} from {lo:g} to {hi:g})",
            "" if n >= need else f"set cells_gap to {need} or more")

    u = advisor.velocity_scale(case)
    pe = u * max(hx[fluid].max(), hy[fluid].max()) / case.physics.nu
    add("cell_reynolds", "ok" if pe <= 100 else "warning",
        f"largest cell Reynolds number: about {pe:.0f}",
        "" if pe <= 100 else "central differences may oscillate in the coarse region; "
        "lower h_max or refine there with [[mesh.refine]]")

    ts = advisor.time_step(case, dx, dy, fluid)
    limit = min(ts["limit_diffusion"], ts["limit_convection"])
    dt = case.time.dt or ts["dt"]
    if case.time.dt is None:
        add("time_step", "ok", f"dt = {dt:.2g} (automatic, set by {ts['controlled_by']})")
    else:
        bad = dt > limit
        add("time_step", "error" if bad else "ok",
            f"dt = {dt:.3g}; estimated stable limit {limit:.3g}",
            f"use dt = \"auto\" or at most {ts['dt']:.2g}" if bad else "")

    if auto:
        for axis, name in enumerate("xy"):
            pts = geometry.lines(case, axis)
            a, b = min(zip(pts, pts[1:]), key=lambda s: s[1] - s[0])
            if (b - a) / 4 < 0.5 * min(t.h_solid, t.h_domain):
                add(f"close_edges_{name}", "warning",
                    f"edges at {name} = {a:g} and {b:g} are very close and force tiny cells",
                    "align them if the offset is not intended; it also reduces dt")

    gaps = [(hi - lo, "xy"[a], lo, hi) for a in (0, 1) for lo, hi in geometry.passages(case, a)]
    if auto and gaps:
        width, ax, lo, hi = min(gaps)
        if width / t.cells_gap < 0.4 * min(t.h_solid, t.h_domain):
            add("narrow", "warning",
                f"the passage in {ax} from {lo:g} to {hi:g} is very narrow: its cells of "
                f"{width / t.cells_gap:.2g} set the cost of the whole case",
                "close it, widen it or lower cells_gap")

    corner = _diagonal_contact(case)
    if corner:
        add("corner", "warning", f"two solids touch only at the corner ({corner[0]:g}, {corner[1]:g})",
            "separate or overlap their edges; the flow there is not well defined")

    from .run import unsupported
    for k, text in enumerate(unsupported(case)):
        add(f"solver_{k}", "warning", f"the solver cannot run this yet: {text}")

    steps = case.time.max_steps
    if case.time.t_end:
        by_time = int(np.ceil(case.time.t_end / dt))
        steps = min(steps, by_time) if steps else by_time
    rank = {"ok": 0, "warning": 1, "error": 2}
    return {
        "status": max((i["status"] for i in items), key=rank.get),
        "items": items,
        "cells": {"x": len(dx), "y": len(dy), "total": int(fluid.size), "fluid": n_fluid},
        "h_min": float(min(dx.min(), dy.min())),
        "h_max": float(max(dx.max(), dy.max())),
        "targets": {"h_solid": t.h_solid, "h_domain": t.h_domain, "h_max": list(t.h_max),
                    "cells_gap": t.cells_gap} if auto else None,
        # Refinement crosses whole rows and columns of a Cartesian grid.
        "refined_far_from_walls": _refined_far(case, x, y, fluid,
                                               min(t.layer_solid, t.layer_domain)),
        "time": {**ts, "dt_used": dt, "steps": steps,
                 "cell_steps": steps * n_fluid if steps else None},
    }


def _wall_cells(case, dx, dy, fluid):
    """Largest first-cell height on the solids and on the domain walls."""
    solid = []
    s = np.pad(~fluid, 1, constant_values=False)
    beside = fluid & (s[1:-1, :-2] | s[1:-1, 2:])
    above = fluid & (s[:-2, 1:-1] | s[2:, 1:-1])
    if beside.any():
        solid.append(dx[beside.any(axis=0)].max())
    if above.any():
        solid.append(dy[above.any(axis=1)].max())
    ends = {"west": dx[0], "east": dx[-1], "south": dy[0], "north": dy[-1]}
    domain = [ends[b.side] for b in case.boundaries if b.type == "wall"]
    return (float(max(solid)) if solid else None), (float(max(domain)) if domain else None)


def _refined_far(case, x, y, fluid, layer) -> float:
    """Share of fluid cells finer than the background but far from every wall."""
    dx, dy = np.diff(x), np.diff(y)
    X, Y = np.meshgrid(0.5 * (x[1:] + x[:-1]), 0.5 * (y[1:] + y[:-1]))
    dist = np.full(X.shape, np.inf)
    for s in case.solids:
        gx = np.maximum(np.maximum(s.min[0] - X, X - s.max[0]), 0)
        gy = np.maximum(np.maximum(s.min[1] - Y, Y - s.max[1]), 0)
        dist = np.minimum(dist, np.hypot(gx, gy))
    away = {"west": X, "east": case.size[0] - X, "south": Y, "north": case.size[1] - Y}
    for b in case.boundaries:
        if b.type == "wall":
            dist = np.minimum(dist, away[b.side])
    hx, hy = np.meshgrid(dx, dy)
    n = advisor.EXTENT["medium"]
    fine = (hx < 0.5 * case.size[0] / n) | (hy < 0.5 * case.size[1] / n)
    return float((fine & fluid & (dist > 5.0 * layer)).sum() / fluid.sum())


def _diagonal_contact(case):
    x, y = geometry.lines(case, 0), geometry.lines(case, 1)
    s = geometry.mask(case, x, y) > 0
    a, b, c, d = s[:-1, :-1], s[:-1, 1:], s[1:, :-1], s[1:, 1:]
    hit = np.argwhere((a & d & ~b & ~c) | (b & c & ~a & ~d))
    return (x[hit[0][1] + 1], y[hit[0][0] + 1]) if len(hit) else None
