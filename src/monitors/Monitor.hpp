#pragma once
#include "core/CaseSetup.hpp"
#include "nlohmann/json_fwd.hpp"
#include "solver/sparse/solver_class_sparse.hpp"
#include <memory>
#include <string>
#include <vector>

// Flow state handed to the monitors.
struct State { Vector u, v, p, T; };

// A quantity extracted from the flow. New ones are added in Monitor.cpp and
// selected by name in the case file; the solver itself does not know them.
class Monitor {
public:
    virtual ~Monitor() = default;
    virtual void record(long /*step*/, double /*time*/, const State&) {}
    // Writes final files into data_dir and returns values for summary.json.
    virtual nlohmann::json finish(const State& s, const std::string& data_dir) = 0;
};

std::vector<std::unique_ptr<Monitor>> make_monitors(const CaseSetup& c, const std::string& data_dir);
