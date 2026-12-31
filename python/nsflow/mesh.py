"""Build a mesh for a case and store it as mesh.json."""
from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import numpy as np

from . import advisor, geometry, quality
from .case import RUNS_DIR, CaseError
from .meshing import auto, zones

FORMAT_VERSION = 1


def build(case) -> dict:
    if case.mesh.mode == "zones":
        x, y = zones.faces(case.mesh.x), zones.faces(case.mesh.y)
        _require_lines(case, x, y)
    else:
        try:
            x, y = auto.generate(case, advisor.targets(case))
        except auto.MeshError as e:
            raise CaseError(f"mesh: {e}") from None
    return assemble(case, x, y)


def assemble(case, x, y) -> dict:
    """Contents of mesh.json for the given grid lines."""
    m = geometry.mask(case, x, y)
    patches = []
    for o in geometry.openings(case):
        b = case.boundaries[o.boundary]
        f = (x, y)[geometry.axis_of(b.side)]
        patches.append({
            "name": b.name, "side": b.side, "type": b.type,
            "first": int(np.searchsorted(f, o.lo)), "last": int(np.searchsorted(f, o.hi)),
            "lo": o.lo, "hi": o.hi, "velocity": list(b.velocity),
            "profile": b.profile, "temperature": b.temperature})
    return {
        "format": "nsflow-mesh", "version": FORMAT_VERSION,
        "case": case.name, "case_hash": case.mesh_hash(),
        "nx": len(x) - 1, "ny": len(y) - 1, "depth": case.depth,
        "x_faces": x.tolist(), "y_faces": y.tolist(),
        "solids": [{"name": s.name, "min": list(s.min), "max": list(s.max),
                    "temperature": s.temperature} for s in case.solids],
        # Run-length encoded [value, count] pairs, row by row from the south;
        # 0 = fluid, k = k-th solid.
        "cell_solid_rle": _rle(m.ravel()),
        # Faces first..last-1 along the side, 0-based.
        "patches": patches,
    }


def _rle(a):
    cuts = np.flatnonzero(np.diff(a)) + 1
    starts = np.concatenate([[0], cuts])
    counts = np.diff(np.concatenate([starts, [len(a)]]))
    return [[int(a[s]), int(n)] for s, n in zip(starts, counts)]


def _require_lines(case, x, y):
    bad = [f"zones: no grid line at {ax} = {p:g}, where the geometry has an edge"
           for ax, a, f in (("x", 0, x), ("y", 1, y))
           for p in geometry.lines(case, a) if p not in f]
    if bad:
        raise CaseError(bad)


def report(case, mesh) -> dict:
    return quality.report(case, np.array(mesh["x_faces"]), np.array(mesh["y_faces"]))


def default_label(case) -> str:
    return case.mesh.level if case.mesh.mode == "auto" else "zones"


def run_dir(case, label=None) -> Path:
    return RUNS_DIR / case.name / (label or default_label(case))


def write_text(path: Path, text: str):
    """Write through a temporary file so an interrupted write leaves the old one."""
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def save(case, mesh, rep, folder: Path):
    folder.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(case.path, folder / "case.toml")
    write_text(folder / "mesh.json", json.dumps(mesh))
    write_text(folder / "mesh_report.json", json.dumps(rep, indent=1))
