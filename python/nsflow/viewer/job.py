"""A solver run in the background, with its progress."""
from __future__ import annotations

import re
import signal
import subprocess
import threading
import time

from .. import run as runmod
from ..case import CaseError

LINE = re.compile(r"step (\d+) of (\d+)  t = (\S+)  change rate (\S+)  at most (\S+) s left")
MAX_POINTS = 400


class Progress:
    """What the page is told about a run. Subclasses start and stop the solver."""

    def __init__(self):
        self._lock = threading.Lock()
        self.folder = None              # of the last run
        self._stop = False
        # state: idle, running, done or failed
        self._now = {"id": 0, "state": "idle"}
        self._history = []

    def busy(self):
        return self._now["state"] == "running"

    def status(self):
        with self._lock:
            out = {**self._now, "busy": self.busy()}
            if out["state"] == "running":
                out["elapsed"] = time.monotonic() - self._began
                h = self._history
                out["history"] = h[::len(h) // MAX_POINTS + 1]
            return out

    def _set(self, **values):
        with self._lock:
            self._now.update(values)

    def _begin(self, folder, settings):
        self._stop, self._history = False, []
        self._began = time.monotonic()
        self.folder = folder
        self._now = {"id": self._now["id"] + 1, "state": "running", "label": folder.name,
                     "step": 0, "steps": settings["max_steps"], "time": 0.0,
                     "rate": None, "steady_tol": settings["steady_tol"], "left": None,
                     "stopping": False, "problems": [], "figures": None}

    def _read(self, line):
        """Take in a line printed by the solver; False if it is not about progress."""
        m = LINE.match(line)
        if m:
            step, steps, t, rate, left = m.groups()
            self._set(step=int(step), steps=int(steps), time=float(t), rate=float(rate), left=float(left))
            if float(rate) > 0:
                with self._lock:
                    self._history.append([float(t), float(rate)])
        return bool(m)

    def forget(self):
        """Back to idle, for another case."""
        self.folder, self._now = None, {"id": self._now["id"], "state": "idle"}


class Job(Progress):
    def __init__(self):
        super().__init__()
        self._thread = self._proc = None

    def busy(self):
        return self._thread is not None and self._thread.is_alive()

    def start(self, case, folder, settings):
        self._proc = None
        self._begin(folder, settings)
        self._thread = threading.Thread(target=self._work, args=(case, folder, settings))
        self._thread.start()

    def stop(self):
        """Ask the solver to finish now; it still writes its results."""
        with self._lock:
            if self._now["state"] != "running":
                return
            self._stop = self._now["stopping"] = True
            if self._proc is not None and self._proc.poll() is None:
                self._proc.send_signal(signal.SIGINT)

    def join(self):
        if self._thread is not None:
            self._thread.join()

    def _launch(self, pairs):
        runmod.require_solver()
        (folder, out), = pairs
        with self._lock:
            self._proc = subprocess.Popen([runmod.SOLVER, folder, out], text=True,
                                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        for line in self._proc.stdout:
            if self._read(line) and self._stop:   # it may have come before the solver could listen
                self._proc.send_signal(signal.SIGINT)
        return [self._proc.wait()]

    def _work(self, case, folder, settings):
        try:
            runmod.solve_all(case, [(folder, settings)], self._launch)
        except CaseError as e:
            early = self._stop and self._proc is not None and self._proc.returncode < 0
            return self._set(state="failed", problems=["stopped before the first step"] if early else e.problems)
        except Exception as e:           # the page must learn about any failure
            return self._set(state="failed", problems=[f"{type(e).__name__}: {e}"])
        self._set(state="done", figures="drawing")
        try:
            from .. import post
            post.figures(folder / "results")
            self._set(figures="ready")
        except Exception as e:
            self._set(figures=f"The figures could not be drawn: {e}")
