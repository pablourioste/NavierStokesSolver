"""Hand-tuned zones: same sinh stretching as the original C++ generator."""
import math

import numpy as np


def segment(n: int, length: float, beta: float, offset: float) -> list[float]:
    # Operation order follows MeshConfig::generate_stretched_coords so that
    # migrated cases reproduce their grids to round-off.
    if abs(beta) < 1e-6:
        delta = length / float(n)
        return [delta * float(i) + offset for i in range(n + 1)]
    focus = -1.0 if beta < 0.0 else 1.0
    vmin = math.sinh(beta * (-1.0 - focus))
    vrange = math.sinh(beta * (1.0 - focus)) - vmin
    out = []
    for i in range(n + 1):
        xi = -1.0 + 2.0 * float(i) / float(n)
        g = ((math.sinh(beta * (xi - focus)) - vmin) / vrange) * 2.0 - 1.0
        out.append((length / 2.0) * (1.0 + g) + offset)
    return out


def faces(z) -> np.ndarray:
    out = [z.edges[0]]
    for a, b, n, beta in zip(z.edges, z.edges[1:], z.cells, z.beta):
        out += segment(n, b - a, beta, a)[1:]
        out[-1] = b                      # zone edges are exact
    return np.array(out)
