// nssolve RUN_DIR OUT_DIR
// Reads RUN_DIR/mesh.json and run.json, writes fields/, data/ and summary.json
// to OUT_DIR. Normally called through "ns solve".
// Exit code: 0 done, 1 invalid input or I/O error, 3 diverged.
#include "core/Simulation.hpp"
#include <csignal>
#include <iostream>

static std::atomic<bool> stop{false};
static_assert(std::atomic<bool>::is_always_lock_free, "used from a signal handler");

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: nssolve RUN_DIR OUT_DIR\n";
        return 1;
    }
    std::signal(SIGINT,  [](int) { stop = true; });
    std::signal(SIGTERM, [](int) { stop = true; });
    try {
        std::streambuf* out = std::cout.rdbuf(nullptr);   // the grid code logs every step
        const CaseSetup setup = load_case(argv[1]);
        std::cout.rdbuf(out);
        Simulation sim(setup, argv[2]);
        const auto status = sim.run(stop);
        sim.write(status);
        if (status == Simulation::Status::Diverged) {
            std::cerr << "error: the solution diverged; reduce dt\n";
            return 3;
        }
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }
}
