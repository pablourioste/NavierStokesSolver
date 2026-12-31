"""Automatic graded Cartesian grid.

Each axis is meshed on its own. The target size grows linearly away from
every wall line, h(x) = min(h_max, h_k + (r-1)|x - x_k|), which gives a cell
to cell ratio close to r. Between two mandatory lines the number of cells is
the integral of 1/h, rounded, so the lines are always hit exactly.
"""
from __future__ import annotations

import numpy as np

from .. import advisor, geometry

MIN_SEGMENT_CELLS = 4
RATIO_LIMIT = 1.2
MAX_CELLS_AXIS = 5000


class MeshError(Exception):
    pass


def _distance(x, lo, hi):
    return np.maximum(np.maximum(lo - x, x - hi), 0.0)


def _axis(lines, caps, h_max, growth):
    """Faces for one axis. caps: (lo, hi, h) with lo == hi for a line."""
    slope = growth - 1.0
    # A short stretch between two lines needs small cells; its neighbours must
    # know about them to grow gradually from there.
    caps = list(caps) + [(a, b, (b - a) / MIN_SEGMENT_CELLS) for a, b in zip(lines, lines[1:])]

    def size(x):
        h = np.full_like(x, h_max)
        for lo, hi, hc in caps:
            h = np.minimum(h, hc + slope * _distance(x, lo, hi))
        return h

    faces = [np.array([lines[0]])]
    total = 0
    for a, b in zip(lines, lines[1:]):
        # Sample finely where cells are small: uniform points plus geometric
        # clusters towards both ends of the segment.
        t = np.linspace(0.0, 1.0, 2001)
        g = np.geomspace(1e-7, 0.5, 400)
        t = np.unique(np.concatenate([t, g, 1.0 - g]))
        x = a + (b - a) * t
        inv = 1.0 / size(x)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (inv[1:] + inv[:-1]) * np.diff(x))])
        n = max(MIN_SEGMENT_CELLS, round(float(cum[-1])))
        total += n
        if total > MAX_CELLS_AXIS:
            raise MeshError(f"the requested sizes need more than {MAX_CELLS_AXIS} cells along "
                            "one axis; raise h_wall, lower the level or simplify small details")
        seg = np.interp(np.linspace(0.0, cum[-1], n + 1), cum, x)
        seg[-1] = b
        faces.append(seg[1:])
    return np.concatenate(faces)


def _worst_ratio(faces):
    w = np.diff(faces)
    r = w[1:] / w[:-1]
    return float(np.maximum(r, 1.0 / r).max()) if len(r) else 1.0


def generate_axis(case, axis: int, t: advisor.Targets) -> np.ndarray:
    lines = geometry.lines(case, axis)
    growth, h_max = case.mesh.growth, t.h_max[axis]
    required = [(lo, hi, t.cells_gap) for lo, hi in geometry.passages(case, axis)]
    required += [(s.min[axis], s.max[axis], t.cells_gap) for s in case.solids
                 if s.min[axis] > 0 and s.max[axis] < case.size[axis]]
    base = [(p, p, h) for p, h in _wall_lines(case, axis, t).items()]
    base += [(lo, hi, h) for a, lo, hi, h in t.caps if a == axis]

    scale = 1.0
    for _ in range(30):
        caps = [(lo, hi, h * scale) for lo, hi, h in base]
        for _ in range(12):
            faces = _axis(lines, caps, h_max * scale, growth)
            short = [(lo, hi, 0.95 * (hi - lo) / n) for lo, hi, n in required
                     if _count(faces, lo, hi) < n]
            if short:
                # Tighten every short interval; each round lowers its limit.
                caps = [c for c in caps if (c[0], c[1]) not in {(s[0], s[1]) for s in short}] + [
                    (lo, hi, min([h] + [0.9 * c[2] for c in caps if (c[0], c[1]) == (lo, hi)]))
                    for lo, hi, h in short]
                continue
            break
        if not short and _worst_ratio(faces) <= max(RATIO_LIMIT, growth):
            return faces
        # Rounding to whole cells matters less on a slightly finer grid.
        scale *= 0.93
    raise MeshError(f"could not satisfy growth and minimum cells along {'xy'[axis]}; "
                    "check for very small details next to large gaps")


def _count(faces, lo, hi) -> int:
    return int(np.searchsorted(faces, hi) - np.searchsorted(faces, lo))


def _wall_lines(case, axis: int, t) -> dict[float, float]:
    """Cell size wanted at every line that carries a wall."""
    out = {}

    def want(p, h):
        out[p] = min(h, out.get(p, h))
    for s in case.solids:
        want(s.min[axis], t.h_solid)
        want(s.max[axis], t.h_solid)
    first, last = ("west", "east") if axis == 0 else ("south", "north")
    for b in case.boundaries:
        if b.type == "wall" and b.side in (first, last):
            want(0.0 if b.side == first else case.size[axis], t.h_domain)
        elif geometry.axis_of(b.side) == axis:
            # Where a condition changes along a side the flow is singular.
            for p in b.range:
                if 0.0 < p < case.size[axis]:
                    want(p, t.h_domain)
    return out


def generate(case, t: advisor.Targets):
    return generate_axis(case, 0, t), generate_axis(case, 1, t)
