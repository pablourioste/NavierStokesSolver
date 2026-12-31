"""The viewer inside a web page: Pyodide runs this, a WebAssembly solver the cases."""
import time

import nshost  # python_worker.js

from nsflow import run as runmod
from nsflow.case import CaseError
from nsflow.viewer import app as appmod
from nsflow.viewer.job import Progress


class Job(Progress):
    """Same as the local one, with the solver in a web worker instead of a process."""

    def start(self, case, folder, settings):
        self._settings, self._errors = settings, []
        self._partial = runmod.prepare(case, folder, settings)
        self._begin(folder, settings)
        nshost.launch((self._partial / "mesh.json").read_text(), (self._partial / "run.json").read_text())

    def stop(self):
        if self.busy():
            self._set(stopping=True)
            nshost.stop()

    def line(self, text):
        if not self._read(text):
            self._errors.append(text)

    def file(self, path, data):
        path = self._partial / path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)

    def remove(self, path):
        (self._partial / path).unlink(missing_ok=True)

    def done(self, code):
        if problems := runmod.failure(code, self._partial, self._settings):
            return self._set(state="failed", problems=problems + self._errors[-3:])
        try:
            runmod.finish(self.folder)
        except (CaseError, OSError, ValueError) as e:
            return self._set(state="failed", problems=[f"{type(e).__name__}: {e}"])
        self._set(state="done", figures="none")


job = Job()
app = appmod.App("vortex_street", job)


def answer(method, address, body):
    return list(appmod.answer(app, method, address, body))


def line(text):
    job.line(text)


def file(path, data):
    job.file(path, data.to_bytes())


def remove(path):
    job.remove(path)


def done(code):
    job.done(code)
