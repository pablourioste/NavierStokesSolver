// Runs the WebAssembly solver on one case and reports to the Python worker.
importScripts("solver.js");
let stopped = false, ns = null;

onmessage = async ({data}) => {
  if (data.stop) { stopped = true; if (ns) ns._ns_stop(); return; }
  try { postMessage({code: await solve(data)}); }
  catch (e) { postMessage({line: "error: " + (e.message || e)}); postMessage({code: 1}); }
};

async function solve({mesh, run}) {
  const line = text => postMessage({line: text});
  ns = await createSolver({print: line, printErr: line});
  const FS = ns.FS, sent = new Set();
  FS.mkdir("/in"); FS.mkdir("/out");
  FS.writeFile("/in/mesh.json", mesh);
  FS.writeFile("/in/run.json", run);
  const send = path => { const bytes = FS.readFile("/out/" + path); postMessage({path, bytes}, [bytes.buffer]); };
  // The solver thins its frames out as it goes: keep the other side the same.
  const frames = () => {
    if (!FS.analyzePath("/out/frames").exists) return;
    const now = new Set(FS.readdir("/out/frames").filter(n => n.endsWith(".f32")));
    for (const n of sent) if (!now.has(n)) { sent.delete(n); postMessage({remove: "frames/" + n}); }
    for (const n of now) if (!sent.has(n)) { sent.add(n); send("frames/" + n); }
  };
  if (ns._ns_open()) return 1;
  if (stopped) ns._ns_stop();
  for (;;) {
    const code = ns._ns_run(0.25);
    frames();
    if (code < 0) { await new Promise(r => setTimeout(r)); continue; }
    const walk = dir => {
      for (const n of FS.readdir("/out" + dir)) {
        if (n === "." || n === ".." || dir === "/frames") continue;
        const path = dir + "/" + n;
        if (FS.isDir(FS.stat("/out" + path).mode)) walk(path); else send(path.slice(1));
      }
    };
    walk("");
    return code;
  }
}
