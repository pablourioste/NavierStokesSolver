"""Fields on the staggered grid: reading, stream function and vorticity.

Kept free of matplotlib, so it also runs in the browser version.
"""
import os
from dataclasses import dataclass
from typing import Optional

import numpy as np


def read_vtk(path):
    """ASCII RECTILINEAR_GRID with one CELL_DATA scalar, as written by the
    solver. Returns (x_edges, y_edges, field[ny_cells, nx_cells])."""
    with open(path) as f:
        tokens = f.read().split()
    coords = {}
    values = None
    i = 0
    while i < len(tokens):
        t = tokens[i]
        if t in ("X_COORDINATES", "Y_COORDINATES", "Z_COORDINATES"):
            n = int(tokens[i + 1])
            coords[t[0]] = np.array(tokens[i + 3:i + 3 + n], dtype=float)
            i += 3 + n
            continue
        if t == "LOOKUP_TABLE":
            values = np.array(tokens[i + 2:], dtype=float)
            break
        i += 1
    xe, ye = coords["X"], coords["Y"]
    nx, ny = len(xe) - 1, len(ye) - 1
    if values is None or values.size < nx * ny:
        raise ValueError(f"{path}: expected {nx * ny} cell values")
    return xe, ye, values[:nx * ny].reshape(ny, nx)


@dataclass
class StaggeredField:
    xf: np.ndarray            # P-cell faces in x  (N+1)
    yf: np.ndarray            # P-cell faces in y  (M+1)
    xc: np.ndarray            # P-cell centres     (N)
    yc: np.ndarray            # P-cell centres     (M)
    p: np.ndarray             # (M, N)     at (xc, yc)
    u: np.ndarray             # (M, N+1)   at (xf, yc)
    v: np.ndarray             # (M+1, N)   at (xc, yf)
    T: Optional[np.ndarray] = None  # (M, N) at (xc, yc)

    @property
    def shape(self):
        return len(self.yc), len(self.xc)

    def u_centre(self):
        return 0.5 * (self.u[:, :-1] + self.u[:, 1:])

    def v_centre(self):
        return 0.5 * (self.v[:-1, :] + self.v[1:, :])


def load_staggered(fields_dir):
    xf, yf, p = read_vtk(os.path.join(fields_dir, "pressure.vtk"))
    _, _, u = read_vtk(os.path.join(fields_dir, "u_velocity.vtk"))
    _, _, v = read_vtk(os.path.join(fields_dir, "v_velocity.vtk"))
    M, N = p.shape
    if u.shape != (M, N + 1) or v.shape != (M + 1, N):
        raise ValueError(f"{fields_dir}: unexpected staggered shapes "
                         f"p{p.shape} u{u.shape} v{v.shape}")
    T = None
    t_path = os.path.join(fields_dir, "temperature.vtk")
    if os.path.exists(t_path):
        T = read_vtk(t_path)[2]
    return StaggeredField(xf, yf, 0.5 * (xf[:-1] + xf[1:]), 0.5 * (yf[:-1] + yf[1:]),
                          p, u, v, T)


# =============================================================================
# Derived quantities on the MAC grid
# =============================================================================
def stream_function(F):
    """psi at P-cell corners (M+1, N+1), with u = dpsi/dy, v = -dpsi/dx and
    psi(x0, y0) = 0. Integrates -v along the bottom row, then u up every
    vertical face line — exact for a discretely divergence-free field."""
    dx = np.diff(F.xf)
    dy = np.diff(F.yf)
    M, N = F.shape
    psi = np.zeros((M + 1, N + 1))
    psi[0, 1:] = -np.cumsum(F.v[0, :] * dx)
    psi[1:, :] = psi[0, :] + np.cumsum(F.u * dy[:, None], axis=0)
    return psi


def vorticity(F, u_south=0.0, u_north=0.0, v_west=0.0, v_east=0.0):
    """omega_z = dv/dx - du/dy at P-cell corners (M+1, N+1). The wall
    tangential velocities close the one-sided differences on the boundary
    (same image-ghost treatment as the solver); None means an open boundary
    (zero normal gradient, e.g. an outlet)."""
    M, N = F.shape
    v_west = F.v[:, :1] if v_west is None else np.full((M + 1, 1), v_west)
    v_east = F.v[:, -1:] if v_east is None else np.full((M + 1, 1), v_east)
    # dv/dx on vertical face lines, v from cell centres; walls use v_west/east
    xs = np.concatenate([[F.xf[0]], F.xc, [F.xf[-1]]])
    vs = np.concatenate([v_west, F.v, v_east], axis=1)
    dvdx = np.diff(vs, axis=1) / np.diff(xs)[None, :]
    ys = np.concatenate([[F.yf[0]], F.yc, [F.yf[-1]]])
    us = np.concatenate([np.full((1, N + 1), u_south), F.u, np.full((1, N + 1), u_north)], axis=0)
    dudy = np.diff(us, axis=0) / np.diff(ys)[:, None]
    return dvdx - dudy
