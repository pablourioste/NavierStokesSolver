#include "core/Simulation.hpp"
#include "Buoyancy.hpp"
#include "EnergySolver.hpp"
#include "MomentumSolver.hpp"
#include "PressurePoissonSystem.hpp"
#include "nlohmann/json.hpp"
#include "operators/DivergenceOperator.hpp"
#include "operators/LaplaceOperator.hpp"
#include "solver/sparse/MicPcg.hpp"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>

using Clock = std::chrono::steady_clock;

static double since(Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
}

Simulation::Simulation(const CaseSetup& setup, std::string out_dir)
    : c_(setup), out_dir_(std::move(out_dir)) {
    std::filesystem::create_directories(out_dir_ + "/fields");
    std::filesystem::create_directories(out_dir_ + "/data");
    s_.u.assign(c_.uMesh.num_active_nodes, 0.0);
    s_.v.assign(c_.vMesh.num_active_nodes, 0.0);
    s_.p.assign(c_.pMesh.num_active_nodes, 0.0);
    s_.T.assign(c_.pMesh.num_active_nodes, 0.5);
    monitors_ = make_monitors(c_, out_dir_ + "/data");
}

Simulation::Status Simulation::run(const std::atomic<bool>& stop) {
    PressurePoissonSystem poisson(c_.pMesh, c_.uMesh, c_.vMesh);
    auto triplets = poisson.assembleMatrix();
    if (!c_.has_outlet) {   // all-Neumann pressure: fix its level in one fluid cell
        Vector unused(c_.pMesh.num_active_nodes, 0.0);
        LaplaceOperator(c_.pMesh).pinReference(triplets, unused, c_.first_fluid_cell);
    }
    const CSRMatrix A = CSRMatrix::fromTriplets(c_.pMesh.num_active_nodes, triplets);
    // "cg" and "pcg" are the solvers of the original code, kept so that its
    // results can be reproduced exactly.
    std::unique_ptr<MicPcg> mic;
    if (c_.pressure_solver == "mic") mic = std::make_unique<MicPcg>(A);
    const bool use_pcg = c_.pressure_solver == "pcg";
    PCG pcg; CG cg;
    pcg.quiet = cg.quiet = true;
    pcg.iteration_cap = cg.iteration_cap = c_.pressure_iteration_cap;

    MomentumSolver momentum(c_.pMesh, c_.uMesh, c_.vMesh, c_.nu);
    EnergySolver energy(c_.pMesh, c_.uMesh, c_.vMesh, c_.alpha, ConvectionScheme::UPWIND);
    momentum.applyBoundaryConditions(s_.u, s_.v);

    Status status = Status::Finished;
    const auto start = Clock::now();
    auto last_print = start;
    double first_half = 0.0;
    Vector u_old, v_old;

    for (long step = 0; step < c_.max_steps; ++step) {
        const bool check = step % 100 == 0 || step + 1 == c_.max_steps;
        if (check) { u_old = s_.u; v_old = s_.v; }

        momentum.advance(s_.u, s_.v, c_.dt);
        // u* on solid faces must be reset before the pressure solve: it would
        // enter the divergence as a flux the projection cannot remove.
        momentum.applyBoundaryConditions(s_.u, s_.v);
        if (c_.energy)
            addBuoyancy(s_.T, s_.v, c_.dt, c_.Ra, c_.Pr, c_.pMesh, c_.vMesh);

        poisson.setVelocityFields(s_.u, s_.v);
        Vector b = poisson.computeRHS(c_.dt, c_.rho);
        if (!c_.has_outlet) b[c_.first_fluid_cell] = 0.0;
        s_.p = mic ? mic->solve(b, s_.p)
             : use_pcg ? pcg.solve(A, b, s_.p) : cg.solve(A, b, s_.p);
        poisson.projectVelocity(s_.p, c_.dt, c_.rho, s_.u, s_.v);
        momentum.applyBoundaryConditions(s_.u, s_.v);

        if (c_.energy) energy.advance(s_.T, s_.u, s_.v, c_.dt);

        for (auto& m : monitors_) m->record(step, step * c_.dt, s_);
        steps_ = step + 1;
        if (steps_ == c_.max_steps / 2) first_half = since(start);

        if (check) {
            double du = 0.0, dv = 0.0;
            bool finite = true;
            for (std::size_t i = 0; i < s_.u.size(); ++i) {
                const double d = std::abs(s_.u[i] - u_old[i]);
                finite = finite && std::isfinite(d);   // std::max would drop a NaN
                du = std::max(du, d);
            }
            for (std::size_t i = 0; i < s_.v.size(); ++i) {
                const double d = std::abs(s_.v[i] - v_old[i]);
                finite = finite && std::isfinite(d);
                dv = std::max(dv, d);
            }
            residual_ = std::max(du, dv) / c_.dt;
            if (!finite) { status = Status::Diverged; break; }
            if (step > 0 && residual_ < c_.steady_tol) { status = Status::Steady; break; }
        }
        if (since(last_print) > 2.0) {
            last_print = Clock::now();
            const double left = since(start) / steps_ * (c_.max_steps - steps_);
            std::printf("step %ld of %ld  t = %.4g  change rate %.3g  at most %.0f s left\n",
                        steps_, c_.max_steps, steps_ * c_.dt, residual_, left);
            std::fflush(stdout);
        }
        if (stop) { status = Status::Interrupted; break; }
    }
    seconds_ = since(start);
    // The first steps start from a cold pressure guess and cost more.
    const long half = c_.max_steps / 2;
    seconds_per_step_ = (first_half > 0.0 && steps_ > half)
        ? (seconds_ - first_half) / (steps_ - half) : seconds_ / steps_;
    unconverged_ = pcg.unconverged + cg.unconverged + (mic ? mic->unconverged : 0);
    return status;
}

double Simulation::max_divergence() const {
    // The zero-gradient outlet is re-imposed after the projection, so the cells
    // that touch it do not conserve mass exactly; they are left out here and
    // covered by mass_imbalance().
    const GridData& g = c_.pMesh;
    const Vector div = DivergenceOperator(g, c_.uMesh, c_.vMesh).apply(s_.u, s_.v);
    double m = 0.0;
    for (int k = 0; k < g.num_active_nodes; ++k) {
        if (g.cells[k].is_solid) continue;
        const int i = g.id_to_i[k], j = g.id_to_j[k];
        if ((i == 1 && g.bound_west[j - 1].type == OUTLET) ||
            (i == g.N_cells_x && g.bound_east[j - 1].type == OUTLET)) continue;
        m = std::max(m, std::abs(div[k]));
    }
    return m * c_.L / c_.U;
}

double Simulation::mass_imbalance() const {
    const GridData& g = c_.pMesh;
    const int N = g.N_cells_x, nu = c_.uMesh.N_cells_x;
    double in = 0.0, out = 0.0;
    for (int j = 1; j <= g.M_cells_y; ++j) {
        const double w = s_.u[(j - 1) * nu] * g.Sw[1][j], e = s_.u[(j - 1) * nu + N] * g.Se[N][j];
        for (double q : { w, -e }) (q > 0 ? in : out) += std::abs(q);
    }
    return in > 0.0 ? std::abs(out - in) / in : 0.0;
}

void Simulation::write_field(const GridData& g, const Vector& f, const std::string& name) const {
    const std::string path = out_dir_ + "/fields/" + name + ".vtk";
    std::ofstream o(path);
    const int N = g.N_cells_x, M = g.M_cells_y;
    o << std::setprecision(17) << "# vtk DataFile Version 2.0\n" << name
      << "\nASCII\nDATASET RECTILINEAR_GRID\nDIMENSIONS " << N + 1 << " " << M + 1 << " 1\n";
    o << "X_COORDINATES " << N + 1 << " double\n";
    for (int i = 0; i <= N; ++i) o << g.xvc[i] << " ";
    o << "\nY_COORDINATES " << M + 1 << " double\n";
    for (int j = 0; j <= M; ++j) o << g.yvc[j] << " ";
    o << "\nZ_COORDINATES 1 double\n0.0\n\nCELL_DATA " << N * M
      << "\nSCALARS " << name << " double 1\nLOOKUP_TABLE default\n";
    for (int k = 0; k < N * M; ++k) o << f[k] << "\n";
    o.flush();
    if (!o) throw std::runtime_error("cannot write " + path);
}

void Simulation::write(Status status) {
    static const char* names[] = { "steady", "finished", "diverged", "interrupted" };
    nlohmann::json sum = {
        {"format", "nsflow-summary"}, {"version", 1}, {"status", names[(int)status]},
        {"steps", steps_}, {"time", steps_ * c_.dt}, {"dt", c_.dt},
        {"seconds", seconds_}, {"seconds_per_step", seconds_per_step_},
        {"unconverged_pressure_solves", unconverged_}
    };
    if (status != Status::Diverged) {   // never store NaN fields as results
        write_field(c_.pMesh, s_.p, "pressure");
        write_field(c_.uMesh, s_.u, "u_velocity");
        write_field(c_.vMesh, s_.v, "v_velocity");
        if (c_.energy) write_field(c_.pMesh, s_.T, "temperature");
        sum["change_rate"] = residual_;
        sum["max_divergence"] = max_divergence();
        if (c_.has_outlet) sum["mass_imbalance"] = mass_imbalance();
        nlohmann::json values = nlohmann::json::object();
        std::size_t k = 0;
        for (const std::string& name : c_.monitors) {
            if (name == "strouhal") continue;   // reported by the forces monitors
            values[name] = monitors_[k++]->finish(s_, out_dir_ + "/data");
        }
        sum["monitors"] = values;
    }
    std::ofstream o(out_dir_ + "/summary.json");
    o << sum.dump(1) << "\n";
    if (!o) throw std::runtime_error("cannot write summary.json");
}
