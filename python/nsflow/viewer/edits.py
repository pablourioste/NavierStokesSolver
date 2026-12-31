"""The viewer's changes to a case file, keeping its comments."""
from __future__ import annotations

import tomlkit

from ..case import SIDES, CaseError
from ..geometry import axis_of

EDITABLE = ("level", "growth", "cells_gap", "h_wall", "h_max")
# Physics, time and output entries of the page, by table of the case file.
SETUP = {"physics": ("Re", "Ra", "Pr", "length", "velocity"),
         "time": ("dt", "t_end", "max_steps", "steady_tol"),
         "output": ("frame_interval", "frame_start")}


def apply_edits(doc, settings=None, solids=None, boundaries=None, setup=None):
    """Apply the viewer's changes to a parsed case file, keeping its comments.

    Preview and save share this function, so what is shown is what is written.
    """
    if settings is not None:
        if not isinstance(settings, dict) or set(settings) - set(EDITABLE):
            raise CaseError("unexpected settings")
        if "mesh" not in doc:
            doc["mesh"] = tomlkit.table()
        table = doc["mesh"]
        table["mode"] = "auto"
        for k in ("x", "y"):
            if k in table:
                del table[k]
        for k in EDITABLE:
            v = settings.get(k)
            if v is not None:
                table[k] = v
            elif k in table:
                del table[k]
    if solids is not None:
        _apply_solids(doc, solids)
    if boundaries is not None:
        _apply_boundaries(doc, boundaries)
    if setup is not None:
        _apply_setup(doc, setup)


def _apply_setup(doc, setup):
    """setup: {table: {key: value}}; None removes an entry."""
    if not isinstance(setup, dict) or any(
            name not in SETUP or not isinstance(values, dict) or set(values) - set(SETUP[name])
            for name, values in setup.items()):
        raise CaseError("unexpected setup")
    for name, values in setup.items():
        for key, v in values.items():
            if v is None:
                if key in doc.get(name, {}):
                    del doc[name][key]
                continue
            if name not in doc:
                doc[name] = tomlkit.table()
            table = doc[name]
            if key not in table or table[key] != v:      # an equal value keeps its notation
                table[key] = v
            if key == "frame_interval" and "frames" in table:
                del table["frames"]


def _number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _pair(v):
    return isinstance(v, list) and len(v) == 2 and all(map(_number, v))


def _sync(doc, kind, items, old, values):
    """Make the [[kind]] tables match items, touching only what changed.

    'was' is an item's name in the file, if any; old lists the names there.
    values(item) gives each entry and its default, which needs no line.
    """
    names = {i.get("was"): i["name"] for i in items if i.get("was")}
    for k in reversed(range(len(old))):
        if old[k] not in names:
            del doc[kind][k]
    kept = [n for n in old if n in names]
    for k, name in enumerate(kept):
        table = doc[kind][k]
        for key, (v, default) in values(next(i for i in items if i.get("was") == name)).items():
            if key in table and table[key] == v:
                continue
            if v != default:
                table[key] = v
            elif key in table:
                del table[key]
    added = [i for i in items if i.get("was") not in kept]
    if added and not kept:
        if kind in doc:
            del doc[kind]
        doc[kind] = tomlkit.aot()
    for i in added:
        t = tomlkit.table()
        t.update({key: v for key, (v, default) in values(i).items() if v != default})
        t.add(tomlkit.nl())
        doc[kind].append(t)
    if not items and kind in doc:
        del doc[kind]
    return names


def _apply_boundaries(doc, boundaries):
    """boundaries: [{was, name, side, type, range, velocity, profile, temperature}]"""
    if not isinstance(boundaries, list) or not all(
            isinstance(b, dict) and b.get("side") in SIDES
            and all(isinstance(b.get(k), str) for k in ("name", "type", "profile"))
            and b["name"].strip() and _pair(b.get("range")) and _pair(b.get("velocity"))
            and (b.get("temperature") is None or _number(b["temperature"])) for b in boundaries):
        raise CaseError("unexpected boundaries")
    size = doc["domain"]["size"]
    _sync(doc, "boundary", boundaries,
          [str(t.get("name", f"{t.get('side')}{k + 1}")) for k, t in enumerate(doc.get("boundary", []))],
          lambda b: {"name": (b["name"], None), "side": (b["side"], None),
                     "range": (b["range"], [0, size[axis_of(b["side"])]]), "type": (b["type"], None),
                     "velocity": (b["velocity"], [0, 0]), "profile": (b["profile"], "uniform"),
                     "temperature": (b.get("temperature"), None)})


def _apply_solids(doc, solids):
    """solids: [{was, name, min, max, temperature}]"""
    if not isinstance(solids, list) or not all(
            isinstance(s, dict) and isinstance(s.get("name"), str)
            and _pair(s.get("min")) and _pair(s.get("max"))
            and (s.get("temperature") is None or _number(s["temperature"])) for s in solids):
        raise CaseError("unexpected solids")
    old = [str(t.get("name", f"solid{k + 1}")) for k, t in enumerate(doc.get("solid", []))]
    names = _sync(doc, "solid", solids, old,
                  lambda s: {"name": (s["name"], None), "shape": ("rect", "rect"), "min": (s["min"], None),
                             "max": (s["max"], None), "temperature": (s.get("temperature"), None)})

    # Monitors follow renamed solids and go away with deleted ones.
    monitors = doc.get("output", {}).get("monitors")
    if monitors is not None:
        new = []
        for m in monitors:
            kind, _, target = str(m).partition(":")
            if kind == "forces" and target in old:
                if target in names:
                    new.append(f"forces:{names[target]}")
            else:
                new.append(str(m))
        if not any(m.startswith("forces:") for m in new):
            new = [m for m in new if m != "strouhal"]
        if new != [str(m) for m in monitors]:
            doc["output"]["monitors"] = new
