#include "core/Simulation.hpp"
#include "Buoyancy.hpp"
#include "nlohmann/json.hpp"
#include "operators/DivergenceOperator.hpp"
#include "operators/LaplaceOperator.hpp"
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
    : c_(setup), out_dir_(std::move(out_dir)),
      poisson_(c_.pMesh, c_.uMesh, c_.vMesh),
      momentum_(c_.pMesh, c_.uMesh, c_.vMesh, c_.nu),
      energy_(c_.pMesh, c_.uMesh, c_.vMesh, c_.alpha, ConvectionScheme::UPWIND) {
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

    auto triplets = poisson_.assembleMatrix();
    if (!c_.has_outlet) {   // all-Neumann pressure: fix its level in one fluid cell
        Vector unused(c_.pMesh.num_active_nodes, 0.0);
        LaplaceOperator(c_.pMesh).pinReference(triplets, unused, c_.first_fluid_cell);
    }
    A_ = CSRMatrix::fromTriplets(c_.pMesh.num_active_nodes, triplets);
    // "cg" and "pcg" are the solvers of the original code, kept so that its
    // results can be reproduced exactly.
    if (c_.pressure_solver == "mic") mic_ = std::make_unique<MicPcg>(A_);
    use_pcg_ = c_.pressure_solver == "pcg";
    pcg_.quiet = cg_.quiet = true;
    pcg_.iteration_cap = cg_.iteration_cap = c_.pressure_iteration_cap;

    momentum_.applyBoundaryConditions(s_.u, s_.v);
    if (c_.max_frames > 0) {
        std::filesystem::create_directories(out_dir_ + "/frames");
        frame_first_ = std::lround(c_.frame_start / c_.dt);
        if (c_.frame_interval > 0.0) frame_every_ = std::max(1L, std::lround(c_.frame_interval / c_.dt));
        if (frame_first_ == 0) save_frame();
    }
}

bool Simulation::finite() const {
    return all_finite(s_.u) && all_finite(s_.v) && all_finite(s_.p) && all_finite(s_.T);
}

void Simulation::step() {
    momentum_.advance(s_.u, s_.v, c_.dt);
    // u* on solid faces must be reset before the pressure solve: it would
    // enter the divergence as a flux the projection cannot remove.
    // The same holds for the buoyancy added next to a solid.
    if (c_.energy && c_.buoyancy != 0.0)
        addBuoyancy(s_.T, s_.v, c_.dt, c_.buoyancy, 1.0, c_.pMesh, c_.vMesh, c_.T_reference);
    momentum_.applyBoundaryConditions(s_.u, s_.v);

    poisson_.setVelocityFields(s_.u, s_.v);
    Vector b = poisson_.computeRHS(c_.dt, c_.rho);
    if (!c_.has_outlet) b[c_.first_fluid_cell] = 0.0;
    // The pressure solver would iterate to its cap on a NaN, step after step.
    if (!all_finite(b)) { diverged_ = true; return; }
    s_.p = mic_ ? mic_->solve(b, s_.p)
         : use_pcg_ ? pcg_.solve(A_, b, s_.p) : cg_.solve(A_, b, s_.p);
    poisson_.projectVelocity(s_.p, c_.dt, c_.rho, s_.u, s_.v);
    momentum_.applyBoundaryConditions(s_.u, s_.v, true);

    if (c_.energy) energy_.advance(s_.T, s_.u, s_.v, c_.dt);
}

Simulation::Status Simulation::run(const std::atomic<bool>& stop, double budget) {
    Status status = Status::Finished;
    const auto start = Clock::now();
    const double before = seconds_;
    auto last_print = start;
    Vector u_old, v_old, T_old;

    while (steps_ < c_.max_steps) {
        const long n = steps_;
        const bool check = n % 100 == 0 || n + 1 == c_.max_steps;
        if (check) { u_old = s_.u; v_old = s_.v; T_old = s_.T; }

        step();
        if (diverged_) { status = Status::Diverged; break; }
        for (auto& m : monitors_) m->record(n, n * c_.dt, s_);
        ++steps_;
        if (steps_ == c_.max_steps / 2) first_half_ = before + since(start);

        if (check) {
            double change = 0.0;
            bool ok = true;
            auto compare = [&](const Vector& now, const Vector& old) {
                for (std::size_t i = 0; i < now.size(); ++i) {
                    const double d = std::abs(now[i] - old[i]);
                    ok = ok && std::isfinite(d);   // std::max would drop a NaN
                    change = std::max(change, d);
                }
            };
            compare(s_.u, u_old);
            compare(s_.v, v_old);
            // The flow can be steady long before the temperature is.
            if (c_.energy) compare(s_.T, T_old);
            residual_ = change / c_.dt;
            if (!ok) { status = Status::Diverged; break; }
            if (n > 0 && residual_ < c_.steady_tol) { status = Status::Steady; break; }
        }
        if (c_.max_frames > 0 && steps_ >= frame_first_ && (steps_ - frame_first_) % frame_every_ == 0)
            save_frame();
        const bool pause = since(start) >= budget;
        if (since(last_print) > 2.0 || (pause && steps_ < c_.max_steps)) {
            last_print = Clock::now();
            const double left = (before + since(start)) / steps_ * (c_.max_steps - steps_);
            std::printf("step %ld of %ld  t = %.4g  change rate %.3g  at most %.0f s left\n",
                        steps_, c_.max_steps, steps_ * c_.dt, residual_, left);
            std::fflush(stdout);
        }
        if (stop) { status = finite() ? Status::Interrupted : Status::Diverged; break; }
        if (pause && steps_ < c_.max_steps) { status = Status::Running; break; }
    }
    seconds_ = before + since(start);
    // The first steps start from a cold pressure guess and cost more.
    const long half = c_.max_steps / 2;
    if (steps_ > 0)
        seconds_per_step_ = (first_half_ > 0.0 && steps_ > half)
            ? (seconds_ - first_half_) / (steps_ - half) : seconds_ / steps_;
    unconverged_ = pcg_.unconverged + cg_.unconverged + (mic_ ? mic_->unconverged : 0);
    return status;
}

// frames/<step>.f32: p, u, v and, with energy, T, row by row, as 32-bit floats.
void Simulation::save_frame() {
    const auto path = [&](long n) {
        char name[32];
        std::snprintf(name, sizeof name, "/frames/%09ld.f32", n);
        return out_dir_ + name;
    };
    // Written under another name first: the viewer reads frames during the run.
    const std::string tmp = out_dir_ + "/frames/writing";
    std::ofstream o(tmp, std::ios::binary);
    std::vector<float> f;
    for (const Vector* a : { &s_.p, &s_.u, &s_.v, c_.energy ? &s_.T : nullptr }) {
        if (!a) continue;
        f.assign(a->begin(), a->end());
        o.write(reinterpret_cast<const char*>(f.data()), std::streamsize(f.size() * sizeof(float)));
    }
    o.close();
    if (!o) throw std::runtime_error("cannot write " + tmp);
    std::filesystem::rename(tmp, path(steps_));
    frames_.push_back(steps_);
    if (c_.frame_interval > 0.0 || (int)frames_.size() <= c_.max_frames) return;
    // Too many: keep every other one and save half as often from now on.
    frame_every_ *= 2;
    std::vector<long> kept;
    for (long n : frames_) {
        if ((n - frame_first_) % frame_every_ == 0) kept.push_back(n);
        else std::filesystem::remove(path(n));
    }
    frames_ = std::move(kept);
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
