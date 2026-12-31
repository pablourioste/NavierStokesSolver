#pragma once
#include "core/CaseSetup.hpp"
#include "monitors/Monitor.hpp"
#include <atomic>
#include <string>

// =============================================================================
// Simulation — the one time loop shared by every case.
//
// Momentum and pressure are always solved; the energy equation and buoyancy
// join when the case asks for them. Nothing here depends on a named scenario:
// differences between cases come from CaseSetup and from the monitors.
//
//   predictor (AB2) -> boundary conditions -> buoyancy -> pressure Poisson
//   -> projection -> boundary conditions -> energy -> monitors
// =============================================================================
class Simulation {
public:
    enum class Status { Steady, Finished, Diverged, Interrupted };

    Simulation(const CaseSetup& setup, std::string out_dir);

    // stop: set from a signal handler to end early and still write results.
    Status run(const std::atomic<bool>& stop);
    // Fields, monitor files and summary.json (only the summary if it diverged).
    void write(Status status);

private:
    void write_field(const GridData& g, const Vector& f, const std::string& name) const;
    double max_divergence() const;
    double mass_imbalance() const;

    const CaseSetup& c_;
    std::string out_dir_;
    State s_;
    std::vector<std::unique_ptr<Monitor>> monitors_;
    long   steps_ = 0;
    double residual_ = 0.0, seconds_ = 0.0, seconds_per_step_ = 0.0;
    long   unconverged_ = 0;
};
