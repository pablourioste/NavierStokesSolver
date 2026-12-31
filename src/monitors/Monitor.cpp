#include "monitors/Monitor.hpp"
#include "nlohmann/json.hpp"
#include "postprocessing/ObstacleForces.hpp"
#include <map>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

using nlohmann::json;

namespace {

std::ofstream open_csv(const std::string& path, const std::string& header) {
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    f << std::setprecision(10) << header << "\n";
    return f;
}

// Drag and lift of one solid at every step, and its shedding frequency.
class Forces : public Monitor {
public:
    Forces(const CaseSetup& c, int solid, const std::string& data_dir, bool strouhal)
        : c_(c), forces_(c.pMesh, c.uMesh, c.vMesh, c.nu, c.rho, solid),
          name_(c.solids[solid - 1]), strouhal_(strouhal),
          file_(open_csv(data_dir + "/forces_" + name_ + ".csv", "step,time,Cd,Cl")) {}

    void record(long step, double time, const State& s) override {
        const double q = 0.5 * c_.rho * c_.U * c_.U * c_.L * c_.depth;
        const auto [Fx, Fy] = forces_.computeForces(s.p, s.u, s.v);
        file_ << step << "," << time << "," << Fx / q << "," << Fy / q << "\n";
        time_.push_back(time); cd_.push_back(Fx / q); cl_.push_back(Fy / q);
    }

    json finish(const State&, const std::string&) override {
        file_.flush();
        json out = { {"Cd_last", cd_.empty() ? 0.0 : cd_.back()},
                     {"Cl_last", cl_.empty() ? 0.0 : cl_.back()} };
        if (strouhal_) out["St"] = strouhal();
        return out;
    }

private:
    // Null unless the lift clearly oscillates for at least five periods.
    json strouhal() const {
        if (cl_.size() < 10) return nullptr;
        const auto mid = cl_.begin() + cl_.size() / 2;
        const auto [lo, hi] = std::minmax_element(mid, cl_.end());
        const double f = estimate_shedding_frequency(time_, cl_);
        const double window = 0.5 * (time_.back() - time_.front());
        if (*hi - *lo < 1e-3 || f * window < 5.0) return nullptr;
        return f * c_.L / c_.U;
    }

    const CaseSetup& c_;
    ObstacleForces forces_;
    std::string name_;
    bool strouhal_;
    std::ofstream file_;
    std::vector<double> time_, cd_, cl_;
};

int nearest(const std::vector<double>& a, double x) {
    int best = 0;
    for (int i = 1; i < (int)a.size(); ++i)
        if (std::abs(a[i] - x) < std::abs(a[best] - x)) best = i;
    return best;
}

// Velocity on the two mid-planes of the domain, at the nearest grid line.
struct MidPlanes {
    std::vector<double> y, u, x, v;
    MidPlanes(const CaseSetup& c, const State& s) {
        const GridData &U = c.uMesh, &V = c.vMesh;
        const int nu = U.N_cells_x, nv = V.N_cells_x;
        std::vector<double> xu(nu), yv(V.M_cells_y);
        for (int k = 0; k < nu; ++k) xu[k] = U.cells[k].x;
        for (int l = 0; l < V.M_cells_y; ++l) yv[l] = V.cells[l * nv].y;
        const int ic = nearest(xu, 0.5 * c.pMesh.xvc.back()), jc = nearest(yv, 0.5 * c.pMesh.yvc.back());
        for (int j = 0; j < U.M_cells_y; ++j) { y.push_back(U.cells[j * nu].y); u.push_back(s.u[j * nu + ic]); }
        for (int i = 0; i < nv; ++i) { x.push_back(V.cells[i].x); v.push_back(s.v[jc * nv + i]); }
    }
};

double max_abs(const std::vector<double>& a) {
    double m = 0.0;
    for (double x : a) m = std::max(m, std::abs(x));
    return m;
}

class Centerlines : public Monitor {
public:
    explicit Centerlines(const CaseSetup& c) : c_(c) {}
    json finish(const State& s, const std::string& dir) override {
        const MidPlanes m(c_, s);
        auto f = open_csv(dir + "/centerline_u.csv", "y,u");
        for (std::size_t k = 0; k < m.y.size(); ++k) f << m.y[k] << "," << m.u[k] << "\n";
        auto g = open_csv(dir + "/centerline_v.csv", "x,v");
        for (std::size_t k = 0; k < m.x.size(); ++k) g << m.x[k] << "," << m.v[k] << "\n";
        return { {"u_max", max_abs(m.u)}, {"v_max", max_abs(m.v)} };
    }
private:
    const CaseSetup& c_;
};

// Average Nusselt number of every isothermal wall and solid, positive when heat
// enters the fluid, plus the mid-plane velocities of the usual benchmark.
class Nusselt : public Monitor {
public:
    explicit Nusselt(const CaseSetup& c) : c_(c) {
        if (!c.energy) throw std::runtime_error("the nusselt monitor needs the energy equation");
    }
    json finish(const State& s, const std::string&) override {
        const GridData& g = c_.pMesh;
        const int N = g.N_cells_x, M = g.M_cells_y;
        json out;
        // A solid can cut a wall into several stretches: average them all.
        std::map<std::string, std::pair<double, double>> walls;
        for (const auto& p : c_.patches) {
            const bool west = p.side == "west", east = p.side == "east", south = p.side == "south";
            const auto& T = west ? g.bound_west_T : east ? g.bound_east_T
                          : south ? g.bound_south_T : g.bound_north_T;
            if (T[p.first].type != WALL_ISOTHERMAL) continue;
            auto& [flux, length] = walls[p.name];
            for (int k = p.first; k < p.last; ++k) {
                const int cell = west ? k * N : east ? k * N + N - 1 : south ? k : (M - 1) * N + k;
                const double dist = west ? g.cells[cell].x - g.xvc[0] : east ? g.xvc[N] - g.cells[cell].x
                                  : south ? g.cells[cell].y - g.yvc[0] : g.yvc[M] - g.cells[cell].y;
                const double ds = (west || east) ? g.yvc[k + 1] - g.yvc[k] : g.xvc[k + 1] - g.xvc[k];
                flux += (T[k].value - s.T[cell]) / dist * ds;
                length += ds;
            }
        }
        for (const auto& [name, sum] : walls) out["Nu_" + name] = sum.first / sum.second * c_.L;
        for (int id = 1; id <= (int)c_.solids.size(); ++id)
            if (!std::isnan(g.solid_temperature[id]))
                out["Nu_solid_" + c_.solids[id - 1]] = solid(s, id);
        const MidPlanes m(c_, s);
        out["u_max"] = max_abs(m.u);
        out["v_max"] = max_abs(m.v);
        return out;
    }
private:
    // Average over the part of the surface in contact with fluid.
    double solid(const State& s, int id) const {
        const GridData& g = c_.pMesh;
        const int N = g.N_cells_x, M = g.M_cells_y;
        double flux = 0.0, length = 0.0;
        for (int k = 0; k < g.num_active_nodes; ++k) {
            if (g.cells[k].is_solid) continue;
            const int i = g.id_to_i[k], j = g.id_to_j[k];
            auto face = [&](bool inside, int n, double dist, double ds) {
                if (!inside || g.cells[n].solid_id != id) return;
                flux += (g.solid_temperature[id] - s.T[k]) / dist * ds;
                length += ds;
            };
            const double dx = g.xvc[i] - g.xvc[i - 1], dy = g.yvc[j] - g.yvc[j - 1];
            face(i < N, k + 1, 0.5 * dx, dy);
            face(i > 1, k - 1, 0.5 * dx, dy);
            face(j < M, k + N, 0.5 * dy, dx);
            face(j > 1, k - N, 0.5 * dy, dx);
        }
        return length > 0.0 ? flux / length * c_.L : 0.0;   // enclosed by other solids
    }

    const CaseSetup& c_;
};

} // namespace

std::vector<std::unique_ptr<Monitor>> make_monitors(const CaseSetup& c, const std::string& dir) {
    const bool strouhal = std::count(c.monitors.begin(), c.monitors.end(), "strouhal") > 0;
    std::vector<std::unique_ptr<Monitor>> out;
    for (const std::string& m : c.monitors) {
        if (m.rfind("forces:", 0) == 0) {
            const auto it = std::find(c.solids.begin(), c.solids.end(), m.substr(7));
            if (it == c.solids.end()) throw std::runtime_error("monitor " + m + ": unknown solid");
            out.push_back(std::make_unique<Forces>(c, int(it - c.solids.begin()) + 1, dir, strouhal));
        }
        else if (m == "centerlines") out.push_back(std::make_unique<Centerlines>(c));
        else if (m == "nusselt")     out.push_back(std::make_unique<Nusselt>(c));
        else if (m != "strouhal")    throw std::runtime_error("unknown monitor " + m);
    }
    return out;
}
