#include "core/Simulation.hpp"
#include "Buoyancy.hpp"
#include "EnergySolver.hpp"
#include "MomentumSolver.hpp"
#include "PressurePoissonSystem.hpp"
#include "nlohmann/json.hpp"
#include "operators/DivergenceOperator.hpp"
#include "operators/LaplaceOperator.hpp"
#include "linear/MicPcg.hpp"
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

static bool all_finite(const Vector& a) {
    for (double x : a) if (!std::isfinite(x)) return false;
    return true;
}

Simulation::Simulation(const CaseSetup& setup, std::string out_dir)
    : c_(setup), out_dir_(std::move(out_dir)) {
    std::filesystem::create_directories(out_dir_ + "/fields");
    std::filesystem::create_directories(out_dir_ + "/data");
    s_.u.assign(c_.uMesh.num_active_nodes, 0.0);
    s_.v.assign(c_.vMesh.num_active_nodes, 0.0);
    s_.p.assign(c_.pMesh.num_active_nodes, 0.0);
    s_.T.assign(c_.pMesh.num_active_nodes, c_.T_initial);
    for (int k = 0; k < c_.pMesh.num_active_nodes; ++k) {
        const double T = c_.pMesh.solid_temperature[c_.pMesh.cells[k].solid_id];
        if (!std::isnan(T)) s_.T[k] = T;
    }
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
    Vector u_old, v_old, T_old;

    for (long step = 0; step < c_.max_steps; ++step) {
        const bool check = step % 100 == 0 || step + 1 == c_.max_steps;
        if (check) { u_old = s_.u; v_old = s_.v; T_old = s_.T; }

        momentum.advance(s_.u, s_.v, c_.dt);
        // u* on solid faces must be reset before the pressure solve: it would
        // enter the divergence as a flux the projection cannot remove.
        // The same holds for the buoyancy added next to a solid.
        if (c_.energy && c_.buoyancy != 0.0)
            addBuoyancy(s_.T, s_.v, c_.dt, c_.buoyancy, 1.0, c_.pMesh, c_.vMesh,
                        c_.T_reference);
        momentum.applyBoundaryConditions(s_.u, s_.v);

        poisson.setVelocityFields(s_.u, s_.v);
        Vector b = poisson.computeRHS(c_.dt, c_.rho);
        if (!c_.has_outlet) b[c_.first_fluid_cell] = 0.0;
        // The pressure solver would iterate to its cap on a NaN, step after step.
        if (!all_finite(b)) { status = Status::Diverged; break; }
        s_.p = mic ? mic->solve(b, s_.p)
             : use_pcg ? pcg.solve(A, b, s_.p) : cg.solve(A, b, s_.p);
        poisson.projectVelocity(s_.p, c_.dt, c_.rho, s_.u, s_.v);
        momentum.applyBoundaryConditions(s_.u, s_.v, true);

        if (c_.energy) energy.advance(s_.T, s_.u, s_.v, c_.dt);

        for (auto& m : monitors_) m->record(step, step * c_.dt, s_);
        steps_ = step + 1;
        if (steps_ == c_.max_steps / 2) first_half = since(start);

        if (check) {
            double change = 0.0;
            bool finite = true;
            auto compare = [&](const Vector& now, const Vector& old) {
                for (std::size_t i = 0; i < now.size(); ++i) {
                    const double d = std::abs(now[i] - old[i]);
                    finite = finite && std::isfinite(d);   // std::max would drop a NaN
                    change = std::max(change, d);
                }
            };
            compare(s_.u, u_old);
            compare(s_.v, v_old);
            // The flow can be steady long before the temperature is.
            if (c_.energy) compare(s_.T, T_old);
            residual_ = change / c_.dt;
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
        if (stop) {
            const bool finite = all_finite(s_.u) && all_finite(s_.v) && all_finite(s_.p) && all_finite(s_.T);
            status = finite ? Status::Interrupted : Status::Diverged;
            break;
        }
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
    // Outlets of the original driver ("original_scheme") are re-imposed after the
    // projection, so the cells that touch them are left out.
    const GridData& g = c_.pMesh;
    const Vector div = DivergenceOperator(g, c_.uMesh, c_.vMesh).apply(s_.u, s_.v);
    double m = 0.0;
    for (int k = 0; k < g.num_active_nodes; ++k) {
        if (g.cells[k].is_solid) continue;
        const int i = g.id_to_i[k], j = g.id_to_j[k];
        auto copied = [](const BoundaryFace& f) { return f.type == OUTLET && !f.projected; };
        if ((i == 1 && copied(g.bound_west[j - 1])) ||
            (i == g.N_cells_x && copied(g.bound_east[j - 1]))) continue;
        m = std::max(m, std::abs(div[k]));
    }
    return m * c_.L / c_.U;
}

double Simulation::mass_imbalance() const {
    const GridData& g = c_.pMesh;
    const int N = g.N_cells_x, M = g.M_cells_y, nu = c_.uMesh.N_cells_x;
    double in = 0.0, out = 0.0;
    auto add = [&](double inward) { (inward > 0 ? in : out) += std::abs(inward); };
    for (int j = 1; j <= M; ++j) {
        add( s_.u[(j - 1) * nu]     * g.Sw[1][j]);
        add(-s_.u[(j - 1) * nu + N] * g.Se[N][j]);
    }
    for (int i = 1; i <= N; ++i) {
        add( s_.v[i - 1]         * g.Ss[i][1]);
        add(-s_.v[M * N + i - 1] * g.Sn[i][M]);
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
