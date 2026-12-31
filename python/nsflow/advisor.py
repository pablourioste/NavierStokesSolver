"""Cell sizes and time step estimated from the physics of the case.

These are a-priori estimates calibrated on the validated grids of this
repository, not a proof of grid independence.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from . import geometry

# Per level: cells across the layer scale, cells per passage or solid side,
# cells per domain extent, and wake cells per reference length.
LAYER = {"coarse": 2.0, "medium": 3.0, "fine": 4.5}
GAP = {"coarse": 10, "medium": 16, "fine": 24}
EXTENT = {"coarse": 40, "medium": 60, "fine": 90}
WAKE = {"coarse": 4.0, "medium": 6.0, "fine": 9.0}
WAKE_LENGTHS = 8.0


@dataclass
class Targets:
    layer_solid: float                    # boundary-layer scale on the solids
    layer_domain: float                   # and on the walls of the domain
    h_solid: float
    h_domain: float
    h_max: tuple[float, float]
    cells_gap: int
    caps: list                            # (axis, lo, hi, h): local upper limits


def layer_scales(case) -> tuple[float, float]:
    """Layer thickness on solids and on domain walls.

    A body grows its own layer over the reference length; the walls of the
    domain grow theirs over the width of the domain.
    """
    p = case.physics
    # The thermal layer is the thinner one when Pr > 1.
    thermal = max(p.Pr, 1.0) ** -0.5 if p.energy else 1.0
    buoyant = p.length * min(1.0, p.Ra ** -0.25) if p.Ra else math.inf
    if p.Re is None:
        return buoyant, buoyant
    width = max(p.length, min(case.size))
    return (min(buoyant, thermal * p.length / math.sqrt(max(p.Re, 1.0))),
            min(buoyant, thermal * min(width, math.sqrt(p.nu * width / p.velocity))))


def velocity_scale(case) -> float:
    """Expected peak speed: buoyant scale, or inflow squeezed by the solids."""
    p = case.physics
    wall = max((max(map(abs, b.velocity)) for b in case.boundaries), default=0.0)
    if p.Ra:
        wall = max(wall, 0.25 * math.sqrt(p.Ra * p.Pr / 0.71) * p.alpha / p.length)
    flow = 0.0
    for o in geometry.openings(case):
        b = case.boundaries[o.boundary]
        if b.type == "inlet":
            n = 0 if b.side in ("west", "east") else 1
            mean = abs(b.velocity[n]) * (2.0 / 3.0 if b.profile == "parabolic" else 1.0)
            flow += mean * (o.hi - o.lo)
    if flow == 0.0:
        return max(wall, p.velocity) if p.Re else wall
    x, y = geometry.lines(case, 0), geometry.lines(case, 1)
    m = geometry.mask(case, x, y) == 0
    dx = [b - a for a, b in zip(x, x[1:])]
    dy = [b - a for a, b in zip(y, y[1:])]
    # Narrowest section across every direction the flow takes, and the outlets.
    ends = [b.side for b in case.boundaries if b.type in ("inlet", "outlet")]
    widths = [sum(o.hi - o.lo for o in geometry.openings(case)
                  if case.boundaries[o.boundary].type == "outlet")]
    if any(s in ("west", "east") for s in ends):
        widths += list(dy @ m)
    if any(s in ("south", "north") for s in ends):
        widths += list(m @ dx)
    return max(wall, p.velocity if p.Re else 0.0, 1.5 * flow / float(min(w for w in widths if w > 0)))


def targets(case) -> Targets:
    s = case.mesh
    solid, domain = layer_scales(case)
    gap = s.cells_gap or GAP[s.level]
    sides = [so.max[a] - so.min[a] for so in case.solids for a in (0, 1)]
    h_max = tuple(s.h_max or L / EXTENT[s.level] for L in case.size)
    h_solid, h_domain = (s.h_wall or min(d / LAYER[s.level], *h_max) for d in (solid, domain))
    caps = [(a, b.min[a], b.max[a], b.h) for b in s.refine for a in (0, 1)]
    # Wake: keep the grid from coarsening too soon downstream of a body.
    if case.solids and s.h_max is None:
        L = min(case.physics.length, max(sides))
        for b in case.boundaries:
            if b.type != "outlet":
                continue
            a = 1 - geometry.axis_of(b.side)
            forward = b.side in ("east", "north")
            for so in case.solids:
                lo, hi = ((so.max[a], so.max[a] + WAKE_LENGTHS * L) if forward
                          else (so.min[a] - WAKE_LENGTHS * L, so.min[a]))
                caps.append((a, max(lo, 0.0), min(hi, case.size[a]), L / WAKE[s.level]))
    return Targets(solid, domain, h_solid, h_domain, h_max, gap, caps)


def time_step(case, dx, dy, fluid) -> dict:
    """Stable step of the explicit AB2 scheme on the smallest fluid cells."""
    import numpy as np
    p = case.physics
    hx, hy = np.meshgrid(dx, dy)
    hx, hy = hx[fluid], hy[fluid]
    diff = max(p.nu, p.alpha) if p.energy else p.nu
    u = velocity_scale(case)
    limit_d = float((1.0 / (4.0 * diff * (hx ** -2 + hy ** -2))).min())
    limit_c = float((1.0 / (u * (1.0 / hx + 1.0 / hy))).min())
    dt = min(0.8 * limit_d, 0.4 * limit_c)
    digits = 1 - math.floor(math.log10(dt))
    down = math.floor(dt * 10 ** digits) / 10 ** digits     # two digits, rounded down
    return {"dt": down, "limit_diffusion": limit_d, "limit_convection": limit_c,
            "velocity_scale": u,
            "controlled_by": "diffusion" if 0.8 * limit_d <= 0.4 * limit_c else "convection"}
