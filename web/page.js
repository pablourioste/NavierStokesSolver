// Stands in for the local server: requests go to Python in a worker.
(() => {
  const worker = new Worker("python_worker.js"), waiting = new Map();
  let last = 0;
  const box = document.createElement("div");
  box.id = "loading"; box.setAttribute("role", "status");
  box.textContent = "Loading…";
  document.body.append(box);
  window.nsCall = (address, body) => new Promise((yes, no) => {
    waiting.set(++last, {yes, no});
    worker.postMessage({id: last, address, body: body === undefined ? null : JSON.stringify(body)});
  });
  const fail = text => {
    box.hidden = false;
    box.textContent = `The solver could not be loaded: ${text}. Reload the page, or install it on your computer.`;
  };
  worker.onerror = e => fail(e.message || "network error");
  worker.onmessage = async ({data}) => {
    if (data.loading) { box.textContent = data.loading; return; }
    if (data.failed) return fail(data.failed);
    if (data.ready) { box.remove(); await begin(); if (D?.results.length) setMode("results"); return; }
    const w = waiting.get(data.id); waiting.delete(data.id);
    if (data.error) w.no(new Error(data.error)); else w.yes([data.status, data.text]);
  };
  addEventListener("beforeunload", e => { if (dirty || live.state === "running") e.preventDefault(); });
})();
