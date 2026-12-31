"""Store a compact reference from solver output (VTK written with 17 digits).

The stored references come from the original driver, kept in the git tag
"original-driver".

Usage: make_baseline.py RUN_DIR OUT.npz SCENARIO CASE_VALUE STEPS DT
Keeps the grid faces, every 7th value of each field and its sum and maximum.
"""
import sys
from pathlib import Path

import numpy as np

STRIDE = 7


def read_vtk(path):
    lines = Path(path).read_text().split("\n")
    get = lambda key: next(i for i, s in enumerate(lines) if s.startswith(key))
    x = np.array(lines[get("X_COORDINATES") + 1].split(), float)
    y = np.array(lines[get("Y_COORDINATES") + 1].split(), float)
    f = np.array(" ".join(lines[get("LOOKUP_TABLE") + 1:]).split(), float)
    assert len(f) == (len(x) - 1) * (len(y) - 1)
    return x, y, f


if __name__ == "__main__":
    run, out, scenario, value, steps, dt = sys.argv[1:]
    data = dict(scenario=scenario, value=float(value), steps=int(steps), dt=float(dt), stride=STRIDE)
    for p in sorted(Path(run).glob("output/*/R[ae]_*/fields/*.vtk")):
        x, y, f = read_vtk(p)
        if p.stem == "pressure":
            data["x_faces"], data["y_faces"] = x, y
        data[p.stem] = f[::STRIDE]
        data[p.stem + "_stats"] = np.array([f.sum(), np.abs(f).max(), (f * f).sum()])
    np.savez_compressed(out, **data)
