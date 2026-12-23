"""
animate_wake.py — looping GIF of the vorticity behind the square cylinder.

Reads the time series written when `snapshot_every` is set in sim_params.txt:

    tools/run_case.sh square_cylinder_breuer 100 --set max_steps=50000 --set ss_tol=0.0 \\
        --set snapshot_start=49000 --set snapshot_every=20
    python3 plotters/animate_wake.py output/square_cylinder_breuer/Re_100/snapshots --frames 45

At Re = 100 one shedding period lasts 900 steps (dt = 1e-3), so 45 snapshots
taken every 20 steps close the loop exactly.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from PIL import Image

import nsplot as ns

D = 0.125                       # obstacle side
X0, Y0 = 1.5, 0.4375            # its lower-left corner (Breuer set-up)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("snapshots", help="output/<scenario>/Re_N/snapshots")
    ap.add_argument("--frames", type=int, default=45, help="snapshots in one shedding period")
    ap.add_argument("--out", default=os.path.join(ns.PROJECT_ROOT, "docs/figures/cylinder_wake.gif"))
    a = ap.parse_args()

    steps = sorted(os.listdir(a.snapshots))[:a.frames]
    fields = [ns.load_staggered(os.path.join(a.snapshots, s)) for s in steps]
    F = fields[0]
    omega = [ns.vorticity(f, v_east=None) * D for f in fields]

    fig = plt.figure(figsize=(12, 3.6), dpi=90)
    ax = fig.add_axes([0, 0, 1, 1])
    x, y = (F.xf - X0) / D, F.yf / D
    mesh = ax.pcolormesh(x, y, omega[0], cmap=ns.CMAP_DIVERGING, vmin=-2.2, vmax=2.2, shading="gouraud")
    ax.add_patch(Rectangle((0, Y0 / D), 1, 1, facecolor="#333333", zorder=3))
    ax.set(xlim=(-3.5, 23.17), ylim=(0, 8))
    ax.set_aspect("equal")
    ax.axis("off")

    frames = []
    for w in omega:
        mesh.set_array(w.ravel())
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
    # One adaptive palette for every frame: smooth colours, no flicker, small file.
    palette = frames[0].quantize(128, method=Image.Quantize.MEDIANCUT)
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    frames[0].save(a.out, save_all=True, append_images=frames[1:], duration=50, loop=0, optimize=False)
    print(a.out)


if __name__ == "__main__":
    main()
