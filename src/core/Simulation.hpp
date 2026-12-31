#pragma once
#include "core/CaseSetup.hpp"
#include "EnergySolver.hpp"
#include "MomentumSolver.hpp"
#include "PressurePoissonSystem.hpp"
#include "linear/MicPcg.hpp"
#include "monitors/Monitor.hpp"
#include <atomic>
#include <limits>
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
    enum class Status { Steady, Finished, Diverged, Interrupted, Running };

    Simulation(const CaseSetup& setup, std::string out_dir);

    // stop: set from a signal handler to end early and still write results.
    // Returns Running after about "budget" seconds; call it again to go on.
    Status run(const std::atomic<bool>& stop,
               double budget = std::numeric_limits<double>::infinity());
    // Fields, monitor files and summary.json (only the summary if it diverged).
    void write(Status status);

private:
    void step();
    void save_frame();
    bool finite() const;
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

    PressurePoissonSystem poisson_;
    CSRMatrix A_;
    std::unique_ptr<MicPcg> mic_;
    bool use_pcg_ = false;
    PCG pcg_;
    CG  cg_;
    MomentumSolver momentum_;
    EnergySolver   energy_;
    bool   diverged_ = false;
    double first_half_ = 0.0;
    long   frame_every_ = 1, frame_first_ = 0;
    std::vector<long> frames_;   // steps of the frames on disk
};
