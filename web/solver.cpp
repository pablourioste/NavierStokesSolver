// The solver as a WebAssembly module: same core as nssolve, run in slices so
// that the worker can listen to "stop" and hand over frames in between.
#include "core/Simulation.hpp"
#include <emscripten/emscripten.h>
#include <iostream>
#include <memory>

static std::unique_ptr<CaseSetup> setup;
static std::unique_ptr<Simulation> sim;
static std::atomic<bool> stop{false};

static int failed(const std::exception& e) {
    std::cerr << "error: " << e.what() << std::endl;
    return 1;
}

extern "C" {

// Reads /in/mesh.json and /in/run.json. 0: ready, 1: error.
EMSCRIPTEN_KEEPALIVE int ns_open() {
    try {
        std::streambuf* out = std::cout.rdbuf(nullptr);   // the grid code logs every step
        setup = std::make_unique<CaseSetup>(load_case("/in"));
        std::cout.rdbuf(out);
        sim = std::make_unique<Simulation>(*setup, "/out");
        return 0;
    } catch (const std::exception& e) { return failed(e); }
}

EMSCRIPTEN_KEEPALIVE void ns_stop() { stop = true; }

// Goes on for about that many seconds. -1: call it again; otherwise the exit
// code of nssolve, with the results written to /out.
EMSCRIPTEN_KEEPALIVE int ns_run(double seconds) {
    try {
        const auto status = sim->run(stop, seconds);
        if (status == Simulation::Status::Running) return -1;
        sim->write(status);
        return status == Simulation::Status::Diverged ? 3 : 0;
    } catch (const std::exception& e) { return failed(e); }
}

}
