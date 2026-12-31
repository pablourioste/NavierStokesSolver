"""Geometry queries: mandatory grid lines, solid mask, openings and passages.

The lines through every solid edge and boundary-patch end split the domain
into coarse blocks, each entirely fluid or entirely solid. All topological
checks run on those blocks, before any mesh exists.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def _regions(fluid) -> int:
    """Number of parts of the fluid that do not touch through a side."""
    left = {tuple(k) for k in np.argwhere(fluid)}
    n = 0
    while left:
        n += 1
        todo = [left.pop()]
        while todo:
            i, j = todo.pop()
            for k in ((i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)):
                if k in left:
                    left.remove(k)
                    todo.append(k)
    return n


@dataclass
class Opening:
    """Part of a boundary patch that touches fluid."""
    boundary: int                 # index in case.boundaries
    lo: float
    hi: float


def axis_of(side: str) -> int:
    """Axis along which a side runs (0 = x, 1 = y)."""
    return 1 if side in ("west", "east") else 0


def lines(case, axis: int) -> list[float]:
    pts = [0.0, case.size[axis]]
    for s in case.solids:
        pts += [s.min[axis], s.max[axis]]
    for b in case.boundaries:
        if axis_of(b.side) == axis:
            pts += b.range
    return sorted(set(pts))


def mask(case, x, y) -> np.ndarray:
    """Solid number (1-based, 0 = fluid) of each cell, shape (ny, nx)."""
    xc = 0.5 * (np.asarray(x[1:]) + np.asarray(x[:-1]))
    yc = 0.5 * (np.asarray(y[1:]) + np.asarray(y[:-1]))
    out = np.zeros((len(yc), len(xc)), dtype=int)
    for k, s in enumerate(case.solids):
        inside = (((yc > s.min[1]) & (yc < s.max[1]))[:, None]
                  & ((xc > s.min[0]) & (xc < s.max[0]))[None, :])
        out[inside] = k + 1
    return out


def side_cells(m: np.ndarray, side: str) -> np.ndarray:
    return {"west": m[:, 0], "east": m[:, -1], "south": m[0], "north": m[-1]}[side]


def openings(case) -> list[Opening]:
    """Contiguous fluid stretches of every boundary patch."""
    x, y = lines(case, 0), lines(case, 1)
    m = mask(case, x, y)
    out = []
    for k, b in enumerate(case.boundaries):
        pts, cells = (x, y)[axis_of(b.side)], side_cells(m, b.side)
        run = None
        for a, c, solid in zip(pts, pts[1:], cells):
            if a >= b.range[0] and c <= b.range[1] and not solid:
                if run is None:
                    run = Opening(k, a, c)
                    out.append(run)
                run.hi = c
            else:
                run = None
    return out


def passages(case, axis: int) -> set[tuple[float, float]]:
    """Fluid gaps along an axis that are closed by a wall at both ends."""
    x, y = lines(case, 0), lines(case, 1)
    m = mask(case, x, y)
    pts = (x, y)[axis]
    rows = m if axis == 0 else m.T
    first, last = ("west", "east") if axis == 0 else ("south", "north")
    wall_first, wall_last = _wall_blocks(case, first), _wall_blocks(case, last)
    out = set()
    for r, row in enumerate(rows):
        start = 0
        for i in range(len(row) + 1):
            if i == len(row) or row[i]:
                if i > start:
                    lo_wall = start > 0 or wall_first[r]
                    hi_wall = i < len(row) or wall_last[r]
                    if lo_wall and hi_wall:
                        out.add((pts[start], pts[i]))
                start = i + 1
    return out


def _wall_blocks(case, side) -> list[bool]:
    pts = lines(case, axis_of(side))
    walls = [b for b in case.boundaries if b.side == side and b.type == "wall"]
    return [any(b.range[0] <= a and c <= b.range[1] for b in walls)
            for a, c in zip(pts, pts[1:])]


def check(case) -> list[str]:
    """Problems that make the case unsolvable, as readable sentences."""
    bad = []
    names = [s.name for s in case.solids]
    if len(set(names)) != len(names):
        bad.append("[[solid]]: names must be unique")
    if len({b.name for b in case.boundaries}) != len(case.boundaries):
        bad.append("[[boundary]]: names must be unique")
    for s in case.solids:
        for a, ax in enumerate("xy"):
            if s.min[a] >= s.max[a]:
                bad.append(f"solid '{s.name}': min must be below max in {ax}")
            if s.min[a] < 0 or s.max[a] > case.size[a]:
                bad.append(f"solid '{s.name}': leaves the domain in {ax}")
    for i, s in enumerate(case.solids):
        for t in case.solids[i + 1:]:
            if all(s.min[a] < t.max[a] and t.min[a] < s.max[a] for a in (0, 1)):
                bad.append(f"solids '{s.name}' and '{t.name}' overlap")
    for b in case.boundaries:
        if not 0 <= b.range[0] < b.range[1] <= case.size[axis_of(b.side)]:
            bad.append(f"boundary '{b.name}': range is empty or leaves the side")
        n = 0 if b.side in ("west", "east") else 1
        if b.type == "inlet":
            inward = b.velocity[n] * (1 if b.side in ("west", "south") else -1)
            if inward <= 0:
                bad.append(f"inlet '{b.name}': its velocity must point into the domain")
        elif b.type == "wall":
            if b.velocity[n] != 0:
                bad.append(f"wall '{b.name}': only a tangential velocity is allowed")
        elif b.velocity != (0.0, 0.0):
            bad.append(f"boundary '{b.name}': '{b.type}' takes no velocity")
        if b.profile == "parabolic" and b.type != "inlet":
            bad.append(f"boundary '{b.name}': only inlets take a parabolic profile")
    for a in (0, 1):
        pts = lines(case, a)
        for p, q in zip(pts, pts[1:]):
            if q - p < 1e-6 * case.size[a]:
                bad.append(f"edges at {'xy'[a]} = {p!r} and {q!r} almost coincide; "
                           "make them equal or separate them")
    if bad:
        return bad

    x, y = lines(case, 0), lines(case, 1)
    m = mask(case, x, y)
    if m.all():
        return ["the solids fill the whole domain"]
    for side in ("west", "east", "south", "north"):
        pts, cells = (x, y)[axis_of(side)], side_cells(m, side)
        for p, q, solid in zip(pts, pts[1:], cells):
            owners = [b.name for b in case.boundaries if b.side == side
                      and b.range[0] <= p and q <= b.range[1]]
            if len(owners) > 1:
                bad.append(f"side {side} [{p:g}, {q:g}]: boundaries overlap ({', '.join(owners)})")
            elif not owners and not solid:
                bad.append(f"side {side} [{p:g}, {q:g}]: no boundary condition assigned")
    ops = openings(case)
    for k, b in enumerate(case.boundaries):
        if not any(o.boundary == k for o in ops):
            bad.append(f"boundary '{b.name}': completely covered by a solid")
    if bad:
        return bad

    n = _regions(m == 0)
    if n > 1:
        bad.append(f"the solids split the fluid into {n} regions that do not connect")
        return bad
    types = {b.type for b in case.boundaries}
    if "inlet" in types and "outlet" not in types:
        bad.append("there is an inlet but no outlet")
    return bad
