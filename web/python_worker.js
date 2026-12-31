// The viewer's Python code (python/nsflow), run by Pyodide. Messages from the
// page: {id, address, body}; answers: {id, status, text} or {id, error}.
const PYODIDE = "https://cdn.jsdelivr.net/pyodide/v@PYODIDE@/full/";
importScripts(PYODIDE + "pyodide.js");

let solver = null;
const wheel = "@TOMLKIT@";

async function start() {
  const say = text => postMessage({loading: text});
  say("Loading Python (about 10 MB, only the first time)…");
  const py = await loadPyodide({indexURL: PYODIDE});
  await py.loadPackage("numpy");
  say("Loading the cases…");
  const get = async name => {
    const r = await fetch(name);
    if (!r.ok) throw new Error(`${name}: ${r.status}`);
    return new Uint8Array(await r.arrayBuffer());
  };
  const [app, tomlkit] = await Promise.all([get("app.zip"), get(wheel)]);
  py.unpackArchive(app, "zip", {extractDir: "/ns"});
  py.unpackArchive(tomlkit, "wheel");
  const api = {}, host = {
    // Called from Python (browser.py)
    launch(mesh, run) {
      solver?.terminate();
      const mine = solver = new Worker("solver_worker.js");
      const over = code => { mine.terminate(); if (solver === mine) solver = null; api.done(code); };
      mine.onmessage = ({data}) => {
        if ("line" in data) api.line(data.line);
        else if ("remove" in data) api.remove(data.remove);
        else if ("path" in data) api.file(data.path, data.bytes);
        else over(data.code);
      };
      mine.onerror = e => { api.line("error: " + (e.message || "the solver could not be loaded")); over(1); };
      mine.postMessage({mesh, run});
    },
    stop() { solver?.postMessage({stop: true}); },
  };
  py.registerJsModule("nshost", host);
  py.runPython("import sys; sys.path[:0] = ['/ns/python', '/ns/web']");
  const module = py.pyimport("browser");
  for (const name of ["answer", "line", "file", "remove", "done"]) api[name] = module[name];
  return api;
}

const ready = start();
ready.then(() => postMessage({ready: true}), e => postMessage({failed: String(e.message || e)}));

onmessage = async ({data: {id, address, body}}) => {
  try {
    const out = (await ready).answer(body === null ? "GET" : "POST", address, body);
    const [status, text] = out.toJs(); out.destroy();
    postMessage({id, status, text});
  } catch (e) { postMessage({id, error: String(e.message || e)}); }
};
