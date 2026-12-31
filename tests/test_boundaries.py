"""Boundary conditions on any side, checked against exact or equivalent solutions."""
import copy
from pathlib import Path

import numpy as np
import pytest

from nsflow import mesh, run
from nsflow.case import CaseError, parse_case
from test_regression import field, launch, needs_solver

SWAP = {"west": "south", "east": "north", "south": "west", "north": "east"}


def side(where, type="wall", **k):
    return {"name": where, "side": where, "type": type, **k}


def grid(length, n):
    return {"edges": [0.0, length], "cells": [n]}


def solve(tmp_path, size, cells, boundaries, physics, solids=(), steps=100000, tol=1e-5,
          monitors=(), x=None, y=None):
    case = parse_case({
        "domain": {"size": list(size)}, "boundary": boundaries, "solid": list(solids),
        "physics": physics,
        "mesh": {"mode": "zones", "x": x or grid(size[0], cells[0]), "y": y or grid(size[1], cells[1])},
        "time": {"max_steps": steps, "steady_tol": tol},
        "output": {"monitors": list(monitors)}}, Path("t.toml"))
    m = mesh.build(case)
    tmp_path.mkdir(exist_ok=True)
    s = launch(tmp_path, m, run.config(case, m))
    assert s["status"] == ("steady" if tol else "finished")
    assert s["unconverged_pressure_solves"] == 0
    f = tmp_path / "out" / "fields"
    nx, ny = m["nx"], m["ny"]
    out = {"u": field(f / "u_velocity.vtk").reshape(ny, nx + 1),
           "v": field(f / "v_velocity.vtk").reshape(ny + 1, nx),
           "p": field(f / "pressure.vtk").reshape(ny, nx), "summary": s}
    if case.physics.energy:
        out["T"] = field(f / "temperature.vtk").reshape(ny, nx)
    return out


@needs_solver
def test_poiseuille_converges_to_the_exact_solution(tmp_path):
    errors = []
    for n in (20, 40):
        r = solve(tmp_path / str(n), (2.0, 1.0), (2 * n, n), [
            side("west", "inlet", velocity=[1.0, 0.0], profile="parabolic"), side("east", "outlet"),
            side("south"), side("north")], {"Re": 10.0})
        y = (np.arange(n) + 0.5) / n
        errors.append(np.abs(r["u"] - (4 * y * (1 - y))[:, None]).max())
        dpdx = (r["p"][:, -1] - r["p"][:, n]).mean() / ((n - 1) / n)
        assert dpdx == pytest.approx(-8 * 0.1, rel=0.01)
        assert r["summary"]["mass_imbalance"] < 1e-7
        assert r["summary"]["max_divergence"] < 1e-5         # outlet cells included
    assert errors[1] < 0.001
    assert np.log2(errors[0] / errors[1]) > 1.8


@needs_solver
def test_symmetry_replaces_half_a_channel(tmp_path):
    ends = [side("west", "inlet", velocity=[1.0, 0.0]), side("east", "outlet")]
    full = solve(tmp_path / "full", (2.0, 1.0), (30, 20),
                 [*ends, side("south"), side("north")], {"Re": 20.0})
    half = solve(tmp_path / "half", (2.0, 0.5), (30, 10),
                 [*ends, side("south"), side("north", "symmetry")], {"Re": 20.0})
    for name, rows in (("u", 10), ("v", 11), ("p", 10)):
        assert np.abs(half[name] - full[name][:rows]).max() < 1e-5, name


@needs_solver
def test_uniform_flow_slides_between_symmetry_sides(tmp_path):
    r = solve(tmp_path, (1.0, 1.0), (12, 12), [
        side("west", "inlet", velocity=[1.0, 0.0]), side("east", "outlet"),
        side("south", "symmetry"), side("north", "symmetry")], {"Re": 50.0})
    assert np.abs(r["u"] - 1).max() < 1e-7 and np.abs(r["v"]).max() < 1e-7


@needs_solver
def test_oblique_inlet(tmp_path):
    """Uniform oblique flow enters through two sides and leaves through the others."""
    r = solve(tmp_path, (1.0, 1.0), (12, 12), [
        side("west", "inlet", velocity=[1.0, 0.5]), side("south", "inlet", velocity=[1.0, 0.5]),
        side("east", "outlet"), side("north", "outlet")], {"Re": 50.0})
    assert np.abs(r["u"] - 1).max() < 1e-6 and np.abs(r["v"] - 0.5).max() < 1e-6


@needs_solver
def test_swapping_the_axes_swaps_the_solution(tmp_path):
    """Every boundary type, split sides and solids, from west to east and from south to north."""
    boundaries = [
        side("west", "inlet", name="in", range=[0.4, 1.0], velocity=[1.0, 0.2], profile="parabolic",
             temperature=0.0),
        side("west", name="below", range=[0.0, 0.4], temperature=1.0),
        side("east", "outlet", name="out", range=[0.0, 0.7]),
        side("east", name="above", range=[0.7, 1.0]),
        side("south", name="fixed", range=[0.0, 0.8], temperature=0.5),
        side("south", name="moving", range=[0.8, 2.0], velocity=[0.5, 0.0]),
        side("north", "symmetry", name="slip", range=[0.0, 1.2]),
        side("north", "outlet", name="vent", range=[1.2, 2.0])]
    solids = [{"name": "hot", "min": [0.5, 0.3], "max": [0.8, 0.6], "temperature": 1.0},
              {"name": "step", "min": [1.4, 0.0], "max": [1.6, 0.2]}]
    x = {"edges": [0.0, 0.5, 0.8, 1.2, 1.4, 1.6, 2.0], "cells": [12, 8, 8, 5, 5, 9]}
    y = {"edges": [0.0, 0.2, 0.3, 0.4, 0.6, 0.7, 1.0], "cells": [6, 3, 3, 6, 3, 8]}
    physics = {"equations": ["momentum", "energy"], "Re": 40.0, "Pr": 0.7}
    a = solve(tmp_path / "a", (2.0, 1.0), None, boundaries, physics, solids, 800, 0.0,
              ["nusselt", "forces:hot"], x, y)
    turned, turned_solids = copy.deepcopy(boundaries), copy.deepcopy(solids)
    for b in turned:
        b["side"] = SWAP[b["side"]]
        if "velocity" in b:
            b["velocity"].reverse()
    for s in turned_solids:
        s["min"].reverse()
        s["max"].reverse()
    b = solve(tmp_path / "b", (1.0, 2.0), None, turned, physics, turned_solids, 800, 0.0,
              ["nusselt", "forces:hot"], y, x)
    for p, q in (("u", "v"), ("v", "u"), ("p", "p"), ("T", "T")):
        assert np.abs(a[p] - b[q].T).max() < 1e-5 * max(1, np.abs(a[p]).max()), p
    for r in (a, b):
        assert r["summary"]["mass_imbalance"] < 1e-6
        assert r["summary"]["max_divergence"] < 1e-3
        assert -1e-9 < r["T"].min() and r["T"].max() < 1 + 1e-9
    na, nb = (r["summary"]["monitors"]["nusselt"] for r in (a, b))
    assert set(na) == {"Nu_below", "Nu_fixed", "Nu_solid_hot", "u_max", "v_max"}
    for k in ("Nu_below", "Nu_fixed", "Nu_solid_hot"):
        assert na[k] == pytest.approx(nb[k], rel=1e-5)


@needs_solver
def test_conduction_from_a_solid(tmp_path):
    r = solve(tmp_path, (1.0, 0.5), None, [
        side("east", temperature=0.0), side("south"), side("north")],     # the slab covers the west
        {"equations": ["momentum", "energy"], "Ra": 1e-6},
        [{"name": "slab", "min": [0.0, 0.0], "max": [0.4, 0.5], "temperature": 1.0}],
        monitors=["nusselt"], tol=1e-6,
        x={"edges": [0.0, 0.4, 1.0], "cells": [4, 12]}, y=grid(0.5, 6))
    nu = r["summary"]["monitors"]["nusselt"]
    assert nu["Nu_solid_slab"] == pytest.approx(1 / 0.6, rel=1e-5)
    assert nu["Nu_east"] == pytest.approx(-1 / 0.6, rel=1e-5)
    x = 0.4 + 0.05 * (np.arange(12) + 0.5)
    assert np.abs(r["T"][:, 4:] - (1 - x) / 0.6).max() < 1e-5
    assert (r["T"][:, :4] == 1).all()


@needs_solver
def test_heated_channel(tmp_path):
    """Developed flow between plates at constant temperature: Nu = 7.541."""
    nx, ny, L = 80, 24, 6.0
    r = solve(tmp_path, (L, 1.0), (nx, ny), [
        side("west", "inlet", velocity=[1.0, 0.0], profile="parabolic", temperature=0.0),
        side("east", "outlet"), side("south", temperature=1.0), side("north", temperature=1.0)],
        {"equations": ["momentum", "energy"], "Re": 20.0, "Pr": 2.5}, monitors=["nusselt"], tol=1e-6)
    alpha, dx, dy, T, u = 1 / 50, L / nx, 1 / ny, r["T"], r["u"]
    nu = r["summary"]["monitors"]["nusselt"]
    walls = alpha * (nu["Nu_south"] + nu["Nu_north"]) * L
    inlet = alpha * ((0.0 - T[:, 0]) / (dx / 2)).sum() * dy
    assert walls + inlet == pytest.approx((u[:, -1] * T[:, -1]).sum() * dy, rel=1e-4)
    i = nx // 2
    uc = 0.5 * (u[:, i] + u[:, i + 1])
    bulk = (uc * T[:, i]).sum() / uc.sum()
    assert 2 * (1 - T[0, i]) / (dy / 2) / (1 - bulk) == pytest.approx(7.541, rel=0.03)


@needs_solver
def test_no_buoyancy_at_the_inlet_temperature(tmp_path):
    r = solve(tmp_path, (1.0, 1.0), (12, 12), [
        side("west", "inlet", velocity=[1.0, 0.0], temperature=0.3), side("east", "outlet"),
        side("south", "symmetry"), side("north", "symmetry")],
        {"equations": ["momentum", "energy"], "Re": 50.0, "Ra": 1e5}, tol=1e-6)
    assert np.abs(r["u"] - 1).max() < 1e-7 and np.abs(r["T"] - 0.3).max() < 1e-8


def test_thermal_input_is_checked():
    def problems(boundaries, **physics):
        with pytest.raises(CaseError) as e:
            parse_case({"domain": {"size": [1, 1]}, "boundary": boundaries,
                        "physics": {"equations": ["momentum", "energy"], **physics}}, Path("t.toml"))
        return str(e.value)
    walls = [side("south"), side("north")]
    text = problems([side("west", "inlet", velocity=[1, 0]), side("east", "outlet", temperature=1), *walls], Re=10)
    assert "needs its 'temperature'" in text and "takes no temperature" in text
    assert "needs 'Ra'" in problems([side("west"), side("east"), *walls])
