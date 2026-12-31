"""Command line: ns build | new | check | mesh | view | solve | post | run | animate | study."""
from __future__ import annotations

import argparse
import dataclasses
import os
import subprocess
import sys

from . import mesh as meshmod
from . import run as runmod
from .case import LEVELS, ROOT, CaseError, create_case, load_case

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


def cmd_build(a):
    try:
        for cmd in (["cmake", "-S", ROOT, "-B", ROOT / "build_cmake"],
                    ["cmake", "--build", ROOT / "build_cmake", "-j", str(os.cpu_count() or 2)]):
            subprocess.run(cmd, check=True)
    except FileNotFoundError:
        raise CaseError("cmake not found; install CMake 3.15 or later") from None
    except subprocess.CalledProcessError:
        raise CaseError("the build failed (see above)") from None


def cmd_new(a):
    dst = create_case(a.name, load_case(a.template).path)
    print(f"Created {dst.relative_to(ROOT)} from '{a.template}'. "
          f"Edit it, then: ns run {a.name}")


def cmd_check(a):
    c = load_case(a.case)
    p = c.physics
    print(f"{c.name}: valid. Domain {c.size[0]:g} x {c.size[1]:g}, {len(c.solids)} solid(s), "
          f"{len(c.boundaries)} boundaries, " +
          ", ".join(f"{k} = {v:g}" for k, v in (("Re", p.Re), ("Ra", p.Ra)) if v))


def load(a):
    """Case of a command, with its --level applied."""
    c = load_case(a.case)
    if a.level:
        if c.mesh.mode == "zones":
            raise CaseError("--level needs mode = \"auto\" in [mesh]; this case uses zones")
        c.mesh = dataclasses.replace(c.mesh, level=a.level)
    return c


def cmd_mesh(a):
    c = load(a)
    m = meshmod.build(c)
    rep = meshmod.report(c, m)
    folder = meshmod.run_dir(c)
    meshmod.save(c, m, rep, folder)
    print(f"{c.name} ({meshmod.default_label(c)})")
    print_report(rep)
    print(f"  saved    {folder.relative_to(ROOT)}/mesh.json")
    return 1 if rep["status"] == "error" else 0


def duration(s):
    return f"{s:.0f} s" if s < 120 else f"{s / 60:.0f} min" if s < 7200 else f"{s / 3600:.1f} h"


def cmd_solve(a):
    c = load(a)
    folder = meshmod.run_dir(c)
    if a.estimate:
        e = runmod.estimate(c, folder)
        print(f"{c.name}: at most about {duration(e['seconds'])} "
              f"({e['steps']} steps of {1000 * e['seconds_per_step']:.2g} ms)")
        return
    s = runmod.solve(c, folder, a.force)
    print(f"{c.name}: {s['status']} after {s['steps']} steps (t = {s['time']:.4g}) "
          f"in {duration(s['seconds'])}")
    if s["status"] == "finished" and s["change_rate"] > c.time.steady_tol > 0:
        print(f"  WARNING  not steady yet: change rate {s['change_rate']:.2g}, "
              f"wanted {c.time.steady_tol:g}. Raise t_end or max_steps")
    if s["unconverged_pressure_solves"] > 0.01 * s["steps"]:
        print(f"  WARNING  the pressure solver hit its iteration cap in "
              f"{s['unconverged_pressure_solves']} of {s['steps']} steps")
    print(f"  largest divergence {s['max_divergence']:.2g}"
          + (f", mass imbalance {s['mass_imbalance']:.2g}" if "mass_imbalance" in s else ""))
    for name, values in s["monitors"].items():
        print(f"  {name}: " + ", ".join(
            f"{k} = {'not periodic' if v is None else format(v, '.5g')}" for k, v in values.items()))
    print(f"  saved    {(folder / 'results').relative_to(ROOT)}/")


def cmd_post(a):
    from . import post
    results = meshmod.run_dir(load(a)) / "results"
    if not results.exists():
        raise CaseError(f"no results in {results}; run: ns solve {a.case}")
    post.figures(results)


def cmd_run(a):
    if cmd_mesh(a) and not a.ignore_quality:
        raise CaseError("the mesh has errors (see above); fix them or add --ignore-quality")
    a.estimate = False
    cmd_solve(a)
    cmd_post(a)


def cmd_animate(a):
    from . import post
    results = meshmod.run_dir(load(a)) / "results"
    if not results.exists():
        raise CaseError(f"no results in {results}; run: ns solve {a.case}")
    n, path = post.animate(results, a.field, a.start, a.end, a.fps, a.width, a.out)
    print(f"{n} frames in {path}")


def cmd_study(a):
    from . import study
    c = load(a)
    folder = meshmod.run_dir(c) / "study"
    out = study.study(c, folder, a.force, a.estimate)
    if a.estimate:
        print(f"{c.name}: at most about {duration(out['seconds'])} (three grids at the same time)")
        return
    print(f"{c.name}: grid study")
    for g in out["grids"]:
        print(f"  {g['name']:<7}{g['nx']} x {g['ny']} cells, dt = {g['dt']:.3g}, {g['status']} at "
              f"t = {g['time']:.4g} in {duration(g['seconds'])}")
    print(f"\n  {'quantity':<24}{'coarse':>11}{'base':>11}{'fine':>11}{'order':>7}{'h -> 0':>11}{'GCI':>8}")
    for name, q in out["quantities"].items():
        if q["verdict"] == "zero":
            continue
        print(f"  {name:<24}" + "".join(f"{v:>11.5g}" for v in q["values"]) + (
            f"{q['order']:>7.2f}{q['extrapolated']:>11.5g}{q['gci']:>8.2%}" if q["verdict"] == "converging"
            else f"  spread {q['spread']:.2%}; {study.NOTES[q['verdict']]}"))
    print("\n  GCI: estimated uncertainty of the fine-grid value. It covers the grid only,\n"
          "  not the choice of domain, model or boundary conditions.")
    if c.time.steady_tol and any(g["status"] == "finished" for g in out["grids"]):
        print("  WARNING  some grid did not reach steady_tol: raise t_end or max_steps")
    if any(g["status"] == "interrupted" for g in out["grids"]):
        print("  WARNING  the runs were interrupted: do not use these numbers")
    print(f"  saved    {folder.relative_to(ROOT)}/")


def cmd_view(a):
    from .viewer import server
    server.serve(a.case, a.port, not a.no_browser)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="ns", description="Geometry, mesh and solver workflow")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build", help="compile the solver (needed once, and after changing src/)")
    p.set_defaults(f=cmd_build)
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
    for name, f, text in (("solve", cmd_solve, "run the solver on the saved mesh"),
                          ("post", cmd_post, "draw the figures of a solved case"),
                          ("run", cmd_run, "mesh, solve and draw in one go")):
        p = sub.add_parser(name, help=text)
        p.add_argument("case")
        p.add_argument("--level", choices=LEVELS)
        p.set_defaults(f=f)
        if name != "post":
            p.add_argument("--force", action="store_true", help="replace existing results")
        if name == "solve":
            p.add_argument("--estimate", action="store_true", help="only estimate how long it takes")
        if name == "run":
            p.add_argument("--ignore-quality", action="store_true",
                           help="solve even if the mesh report has errors")
    p = sub.add_parser("animate", help="make a GIF of the saved frames")
    p.add_argument("case")
    p.add_argument("--level", choices=LEVELS)
    p.add_argument("--field", default="vorticity", help="speed, pressure, vorticity or temperature")
    p.add_argument("--from", dest="start", type=float, default=0.0, metavar="T", help="first time")
    p.add_argument("--to", dest="end", type=float, default=float("inf"), metavar="T", help="last time")
    p.add_argument("--fps", type=float, default=15)
    p.add_argument("--width", type=int, default=1000, help="in pixels")
    p.add_argument("--out", help="default: animation_<field>.gif in the results folder")
    p.set_defaults(f=cmd_animate)
    p = sub.add_parser("study", help="solve on three grids; estimate order and uncertainty")
    p.add_argument("case")
    p.add_argument("--level", choices=LEVELS, help="grid in the middle of the study")
    p.add_argument("--force", action="store_true", help="replace an existing study")
    p.add_argument("--estimate", action="store_true", help="only estimate how long it takes")
    p.set_defaults(f=cmd_study)
    p = sub.add_parser("view", help="draw, mesh, run and see a case in the browser")
    p.add_argument("case", nargs="?", default="vortex_street")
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
