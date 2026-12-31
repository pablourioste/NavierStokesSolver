"""Read and validate a case.toml file.

The fluid region is the rectangle [0, Lx] x [0, Ly] minus the solids.
Every problem found is collected and reported at once in a CaseError.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CASES_DIR = ROOT / "cases"
RUNS_DIR = ROOT / "runs"

SIDES = ("west", "east", "south", "north")
BC_TYPES = ("wall", "inlet", "outlet", "symmetry")
LEVELS = ("coarse", "medium", "fine")


class CaseError(Exception):
    def __init__(self, problems):
        self.problems = [problems] if isinstance(problems, str) else list(problems)
        super().__init__("\n".join(self.problems))


@dataclass
class Solid:
    name: str
    min: tuple[float, float]
    max: tuple[float, float]
    temperature: float | None = None      # None: adiabatic surface


@dataclass
class Boundary:
    name: str
    side: str
    type: str
    range: tuple[float, float]            # along the side, physical coordinates
    velocity: tuple[float, float] = (0.0, 0.0)
    profile: str = "uniform"              # or "parabolic" (velocity = peak value)
    temperature: float | None = None      # None: adiabatic


@dataclass
class Physics:
    equations: list[str]
    velocity: float
    length: float
    nu: float
    density: float = 1.0
    Re: float | None = None
    Ra: float | None = None
    Pr: float = 0.71

    @property
    def energy(self) -> bool:
        return "energy" in self.equations

    @property
    def alpha(self) -> float:
        """Thermal diffusivity."""
        return self.nu / self.Pr

    @property
    def buoyancy(self) -> float:
        """Vertical acceleration per unit temperature; Ra is based on a unit difference."""
        return (self.Ra or 0.0) * self.nu * self.alpha / self.length ** 3


@dataclass
class AxisZones:
    edges: list[float]
    cells: list[int]
    beta: list[float]


@dataclass
class RefineBox:
    min: tuple[float, float]
    max: tuple[float, float]
    h: float


@dataclass
class MeshSettings:
    mode: str = "auto"
    level: str = "medium"
    growth: float = 1.1
    cells_gap: int | None = None          # None: chosen from the level
    h_wall: float | None = None
    h_max: float | None = None
    refine: list[RefineBox] = field(default_factory=list)
    x: AxisZones | None = None            # mode = "zones" only
    y: AxisZones | None = None


@dataclass
class Time:
    dt: float | None = None               # None: automatic
    t_end: float | None = None
    max_steps: int | None = None
    steady_tol: float = 0.0


@dataclass
class Frames:
    """Fields saved along the run, to see how the flow evolves."""
    count: int = 100                      # at most, spread over the run; 0 saves none
    interval: float | None = None         # or one every this much time
    start: float = 0.0


@dataclass
class Case:
    name: str
    path: Path
    size: tuple[float, float]
    depth: float
    solids: list[Solid]
    boundaries: list[Boundary]
    physics: Physics
    mesh: MeshSettings
    time: Time
    monitors: list[str]
    frames: Frames = field(default_factory=Frames)

    def mesh_hash(self) -> str:
        """Fingerprint of everything the mesh depends on."""
        data = {k: v for k, v in asdict(self).items()
                if k in ("size", "depth", "solids", "boundaries", "physics", "mesh")}
        text = json.dumps(data, sort_keys=True, default=list)
        return hashlib.sha256(text.encode()).hexdigest()[:16]


class _Reader:
    """Typed access to a TOML table that records problems instead of raising."""

    def __init__(self, table, where, problems):
        self.where, self.problems = where, problems
        self.t = table if isinstance(table, dict) else {}
        if not isinstance(table, dict):
            self.bad("must be a table")
        self.used = set()

    def bad(self, msg):
        self.problems.append(f"{self.where}: {msg}")

    def raw(self, key, default=None):
        self.used.add(key)
        return self.t.get(key, default)

    def num(self, key, default=None, required=False, positive=False):
        v = self.raw(key)
        if v is None:
            if required:
                self.bad(f"'{key}' is missing")
                return 1.0
            return default
        if isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v):
            self.bad(f"'{key}' must be a finite number")
            return default if default is not None else 1.0
        if positive and v <= 0:
            self.bad(f"'{key}' must be > 0")
            return default if default is not None else 1.0
        return float(v)

    def integer(self, key, default=None, minimum=1):
        v = self.raw(key)
        if v is None:
            return default
        if isinstance(v, bool) or not isinstance(v, int) or v < minimum:
            self.bad(f"'{key}' must be an integer >= {minimum}")
            return default
        return v

    def pair(self, key, default=None, required=False):
        v = self.raw(key)
        if v is None:
            if required:
                self.bad(f"'{key}' is missing")
            return default
        ok = (isinstance(v, list) and len(v) == 2 and
              all(isinstance(a, (int, float)) and not isinstance(a, bool)
                  and math.isfinite(a) for a in v))
        if not ok:
            self.bad(f"'{key}' must be a pair of numbers")
            return default
        return (float(v[0]), float(v[1]))

    def text(self, key, default=None, choices=None):
        v = self.raw(key, default)
        if v is None:
            self.bad(f"'{key}' is missing")
            return choices[0] if choices else ""
        if not isinstance(v, str) or (choices and v not in choices):
            self.bad(f"'{key}' must be " +
                     (f"one of: {', '.join(choices)}" if choices else "text"))
            return choices[0] if choices else str(v)
        return v

    def items(self, key):
        v = self.raw(key, [])
        if not isinstance(v, list):
            self.bad(f"'{key}' must be a list")
            return []
        return v

    def finish(self):
        for k in self.t:
            if k not in self.used:
                self.bad(f"unknown entry '{k}'")


def _zones(table, where, length, problems):
    r = _Reader(table, where, problems)
    edges, cells = r.items("edges"), r.items("cells")
    beta = r.raw("beta", [0.0] * len(cells))
    r.finish()

    def numbers(v):
        return isinstance(v, list) and all(
            isinstance(a, (int, float)) and not isinstance(a, bool)
            and math.isfinite(a) for a in v)
    if not (numbers(edges) and numbers(beta) and len(edges) >= 2
            and len(cells) == len(edges) - 1 == len(beta)):
        r.bad("needs n+1 'edges', n 'cells' and n 'beta'")
        return None
    if any(b <= a for a, b in zip(edges, edges[1:])):
        r.bad("'edges' must increase")
    if edges[0] != 0.0 or edges[-1] != length:
        r.bad(f"'edges' must go from 0 to {length:g}")
    if any(isinstance(c, bool) or not isinstance(c, int) or c < 1 for c in cells):
        r.bad("'cells' must be integers >= 1")
        return None
    return AxisZones([float(e) for e in edges], list(cells), [float(b) for b in beta])


def mesh_settings(table, size, problems) -> MeshSettings:
    r = _Reader(table, "[mesh]", problems)
    s = MeshSettings(
        mode=r.text("mode", "auto", ("auto", "zones")),
        level=r.text("level", "medium", LEVELS),
        growth=r.num("growth", 1.1),
        cells_gap=r.integer("cells_gap", minimum=2),
        h_wall=r.num("h_wall", positive=True),
        h_max=r.num("h_max", positive=True))
    if not 1.01 <= s.growth <= 1.2:
        r.bad("'growth' must be between 1.01 and 1.2")
        s.growth = 1.1
    for k, t in enumerate(r.items("refine")):
        b = _Reader(t, f"[[mesh.refine]] #{k + 1}", problems)
        lo, hi = b.pair("min", (0., 0.), True), b.pair("max", (1., 1.), True)
        s.refine.append(RefineBox(lo, hi, b.num("h", required=True, positive=True)))
        if lo[0] >= hi[0] or lo[1] >= hi[1]:
            b.bad("'min' must be below 'max'")
        b.finish()
    x, y = r.raw("x"), r.raw("y")
    if s.mode == "zones":
        s.x = _zones(x, "[mesh.x]", size[0], problems)
        s.y = _zones(y, "[mesh.y]", size[1], problems)
    r.finish()
    return s


def _physics(table, problems) -> Physics:
    r = _Reader(table, "[physics]", problems)
    eqs = r.raw("equations", ["momentum"])
    if (not isinstance(eqs, list) or "momentum" not in eqs
            or any(e not in ("momentum", "energy") for e in eqs)):
        r.bad("'equations' must be [\"momentum\"] or [\"momentum\", \"energy\"]")
        eqs = ["momentum"]
    p = Physics(eqs, r.num("velocity", 1.0, positive=True), r.num("length", 1.0, positive=True),
                1.0, r.num("density", 1.0, positive=True), r.num("Re", positive=True),
                r.num("Ra", positive=True), r.num("Pr", 0.71, positive=True))
    if p.energy:
        # Without Re, the Ra-Pr (de Vahl Davis) scaling: diffusivity 1, viscosity Pr.
        if p.Ra is None and p.Re is None:
            r.bad("the energy equation needs 'Ra' (natural convection), 'Re' (forced) or both (mixed)")
        p.nu = p.velocity * p.length / p.Re if p.Re else p.Pr
    else:
        if p.Re is None or p.Ra is not None:
            r.bad("needs 'Re' (and no 'Ra') when only momentum is solved")
        p.nu = p.velocity * p.length / (p.Re or 1.0)
    r.finish()
    return p


def all_cases() -> list[str]:
    return sorted(d.parent.name for d in CASES_DIR.glob("*/case.toml"))


def create_case(name: str, template: Path) -> Path:
    """Copy a case file to cases/<name>/."""
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", name):
        raise CaseError("use only letters, digits, '-' and '_' in the case name")
    folder = CASES_DIR / name
    if folder.exists():
        raise CaseError(f"{folder} already exists")
    folder.mkdir(parents=True)
    (folder / "case.toml").write_bytes(template.read_bytes())
    return folder / "case.toml"


def find_case(ref: str) -> Path:
    """Accept a name in cases/, a case directory or a path to a .toml file."""
    for p in (Path(ref), CASES_DIR / ref):
        if p.is_file():
            return p.resolve()
        if (p / "case.toml").is_file():
            return (p / "case.toml").resolve()
    known = all_cases()
    raise CaseError(f"case '{ref}' not found. Available: {', '.join(known) or 'none'}")


def load_case(ref) -> Case:
    path = find_case(str(ref))
    try:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
    except (tomllib.TOMLDecodeError, UnicodeDecodeError) as e:
        raise CaseError(f"{path}: {e}") from None
    return parse_case(data, path)


def parse_case(data: dict, path: Path) -> Case:
    from . import geometry
    problems: list[str] = []
    top = _Reader(data, "case", problems)

    d = _Reader(top.raw("domain", {}), "[domain]", problems)
    size = d.pair("size", (1.0, 1.0), required=True)
    depth = d.num("depth", 0.1, positive=True)
    d.finish()
    if min(size) <= 0:
        raise CaseError(problems + ["[domain]: 'size' must be positive"])

    solids = []
    for k, t in enumerate(top.items("solid")):
        r = _Reader(t, f"[[solid]] #{k + 1}", problems)
        name = r.text("name", f"solid{k + 1}")
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name):
            r.bad("'name' may only have letters, digits, '-' and '_'")
        shape = r.raw("shape", "rect")
        if shape in ("circle", "polygon"):
            r.bad(f"shape '{shape}' is reserved for a later version; only 'rect' works today")
            continue
        if shape != "rect":
            r.bad("'shape' must be 'rect'")
            continue
        lo, hi = r.pair("min", (0., 0.), True), r.pair("max", size, True)
        solids.append(Solid(name, lo, hi, r.num("temperature")))
        r.finish()

    boundaries = []
    for k, t in enumerate(top.items("boundary")):
        r = _Reader(t, f"[[boundary]] #{k + 1}", problems)
        side = r.text("side", choices=SIDES)
        full = (0.0, size[1] if side in ("west", "east") else size[0])
        b = Boundary(r.text("name", f"{side}{k + 1}"), side,
                     r.text("type", choices=BC_TYPES), r.pair("range", full),
                     r.pair("velocity", (0.0, 0.0)),
                     r.text("profile", "uniform", ("uniform", "parabolic")),
                     r.num("temperature"))
        r.finish()
        boundaries.append(b)

    physics = _physics(top.raw("physics", {}), problems)
    settings = mesh_settings(top.raw("mesh", {}), size, problems)

    r = _Reader(top.raw("time", {}), "[time]", problems)
    dt = r.raw("dt", "auto")
    time = Time(None if dt == "auto" else r.num("dt", positive=True),
                r.num("t_end", positive=True), r.integer("max_steps"),
                r.num("steady_tol", 0.0))
    if time.steady_tol < 0:
        r.bad("'steady_tol' must be >= 0")
    r.finish()

    o = _Reader(top.raw("output", {}), "[output]", problems)
    monitors = o.items("monitors")
    count = o.integer("frames", 100, minimum=0)
    frames = Frames(count, o.num("frame_interval", positive=True), o.num("frame_start", 0.0))
    if frames.start < 0:
        o.bad("'frame_start' must be >= 0")
    if frames.interval and "frames" in o.t:
        o.bad("give 'frames' or 'frame_interval', not both")
    o.finish()
    top.finish()

    case = Case(path.parent.name if path.name == "case.toml" else path.stem, path, size,
                depth, solids, boundaries, physics, settings, time, monitors, frames)
    names = {s.name for s in solids}
    for m in monitors:
        kind, _, target = str(m).partition(":")
        if kind not in ("forces", "strouhal", "centerlines", "nusselt"):
            problems.append(f"[output]: unknown monitor '{m}'")
        elif kind == "forces" and target not in names:
            problems.append(f"[output]: monitor '{m}' does not name a solid")
    if physics.energy:
        for b in boundaries:
            if b.type == "inlet" and b.temperature is None:
                problems.append(f"inlet '{b.name}': the energy equation needs its 'temperature'")
            if b.type in ("outlet", "symmetry") and b.temperature is not None:
                problems.append(f"boundary '{b.name}': '{b.type}' takes no temperature")
    problems += geometry.check(case)
    if problems:
        raise CaseError(problems)
    return case
