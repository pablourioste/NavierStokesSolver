"""Command line: ns new | check | mesh | view."""
from __future__ import annotations

import argparse
import dataclasses
import re
import sys

from . import mesh as meshmod
from .case import CASES_DIR, LEVELS, ROOT, CaseError, load_case

MARK = {"ok": "  ok     ", "warning": "  WARNING", "error": "  ERROR  "}


def print_report(rep):
    c, t = rep["cells"], rep["time"]
    print(f"  {c['x']} x {c['y']} cells ({c['fluid']} fluid), "
          f"h from {rep['h_min']:.3g} to {rep['h_max']:.3g}")
    for i in rep["items"]:
        print(f"{MARK[i['status']]} {i['text']}")
        if i["advice"]:
            print(f"            -> {i['advice']}")
    if rep["refined_far_from_walls"] > 0.02:
        print(f"  note     {rep['refined_far_from_walls']:.0%} of the cells are refined away from "
              "walls (refined rows and columns cross the whole domain)")
    if t["steps"]:
        print(f"  cost     up to {t['steps']} steps, {t['cell_steps']:.2g} cell updates")


def cmd_new(a):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", a.name):
        raise CaseError("use only letters, digits, '-' and '_' in the case name")
    src = load_case(a.template).path
    dst = CASES_DIR / a.name
    if dst.exists():
        raise CaseError(f"{dst} already exists")
    dst.mkdir(parents=True)
    (dst / "case.toml").write_bytes(src.read_bytes())
    print(f"Created {(dst / 'case.toml').relative_to(ROOT)} from '{a.template}'. "
          f"Edit it, then: ns mesh {a.name}")


def cmd_check(a):
    c = load_case(a.case)
    p = c.physics
    print(f"{c.name}: valid. Domain {c.size[0]:g} x {c.size[1]:g}, {len(c.solids)} solid(s), "
          f"{len(c.boundaries)} boundaries, " + (f"Ra = {p.Ra:g}" if p.energy else f"Re = {p.Re:g}"))


def cmd_mesh(a):
    c = load_case(a.case)
    if a.level:
        if c.mesh.mode == "zones":
            raise CaseError("--level needs mode = \"auto\" in [mesh]; this case uses zones")
        c.mesh = dataclasses.replace(c.mesh, level=a.level)
    m = meshmod.build(c)
    rep = meshmod.report(c, m)
    folder = meshmod.run_dir(c)
    meshmod.save(c, m, rep, folder)
    print(f"{c.name} ({meshmod.default_label(c)})")
    print_report(rep)
    print(f"  saved    {folder.relative_to(ROOT)}/mesh.json")
    return 1 if rep["status"] == "error" else 0


def cmd_view(a):
    from .viewer import server
    server.serve(a.case, a.port, not a.no_browser)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="ns", description="Geometry, mesh and solver workflow")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("new", help="create a case from a template")
    p.add_argument("name")
    p.add_argument("--template", default="square_cylinder", metavar="CASE")
    p.set_defaults(f=cmd_new)
    p = sub.add_parser("check", help="validate a case without meshing")
    p.add_argument("case")
    p.set_defaults(f=cmd_check)
    p = sub.add_parser("mesh", help="generate the mesh and its quality report")
    p.add_argument("case")
    p.add_argument("--level", choices=LEVELS)
    p.set_defaults(f=cmd_mesh)
    p = sub.add_parser("view", help="open the local mesh viewer")
    p.add_argument("case")
    p.add_argument("--port", type=int, default=0, help="default: any free port")
    p.add_argument("--no-browser", action="store_true")
    p.set_defaults(f=cmd_view)
    a = ap.parse_args(argv)
    try:
        return a.f(a) or 0
    except CaseError as e:
        for line in e.problems:
            print(f"error: {line}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
