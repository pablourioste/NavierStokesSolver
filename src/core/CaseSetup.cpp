#include "core/CaseSetup.hpp"
#include "nlohmann/json.hpp"
#include <cmath>
#include <fstream>
#include <stdexcept>

using nlohmann::json;

namespace {

json read_json(const std::string& path, const std::string& format) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    json j = json::parse(f);
    if (j.at("format") != format || j.at("version") != 1)
        throw std::runtime_error(path + ": expected " + format + " version 1");
    return j;
}

void check_faces(const std::vector<double>& f, std::size_t n, const char* name) {
    if (n < 2 || f.size() != n + 1)
        throw std::runtime_error(std::string("mesh.json: wrong number of ") + name);
    for (std::size_t i = 1; i < f.size(); ++i)
        if (!(f[i] > f[i - 1]) || !std::isfinite(f[i]))
            throw std::runtime_error(std::string("mesh.json: ") + name + " must increase");
}

struct Side { std::vector<BoundaryFace>* velocity; std::vector<BoundaryFace>* thermal; bool vertical; };

Side side_of(GridData& g, const std::string& s) {
    if (s == "west")  return { &g.bound_west,  &g.bound_west_T,  true };
    if (s == "east")  return { &g.bound_east,  &g.bound_east_T,  true };
    if (s == "south") return { &g.bound_south, &g.bound_south_T, false };
    if (s == "north") return { &g.bound_north, &g.bound_north_T, false };
    throw std::runtime_error("mesh.json: unknown side " + s);
}

void apply_patch(GridData& g, const json& p, bool original_scheme) {
    const std::string type = p.at("type");
    const Side side = side_of(g, p.at("side"));
    const int first = p.at("first"), last = p.at("last");
    if (first < 0 || last <= first || last > (int)side.velocity->size())
        throw std::runtime_error("mesh.json: boundary range outside the grid");
    const double vx = p.at("velocity").at(0), vy = p.at("velocity").at(1);
    const double normal = side.vertical ? vx : vy, tangential = side.vertical ? vy : vx;
    const double lo = p.at("lo"), hi = p.at("hi");

    const std::vector<double>& at = side.vertical ? g.yvc : g.xvc;
    for (int k = first; k < last; ++k) {
        BoundaryFace& f = (*side.velocity)[k];
        BoundaryFace& t = (*side.thermal)[k];
        f.boco = p.at("name");
        if (type == "wall") {
            f.type  = tangential != 0.0 ? WALL_FIXED_VALUE : WALL_ADIABATIC;
            f.value = tangential;
        } else if (type == "inlet") {
            const double s = 0.5 * (at[k] + at[k + 1]);
            const double shape = p.at("profile") == "parabolic"
                ? 4.0 * (s - lo) * (hi - s) / ((hi - lo) * (hi - lo)) : 1.0;
            f.type = t.type = INLET;
            f.value = normal * shape;
            f.tangential = tangential * shape;
        } else if (type == "outlet") {
            f.type = OUTLET;
            f.projected = f.free_tangential = !original_scheme;
        } else if (type == "symmetry") {
            f.type = SYMMETRY;
            f.free_tangential = true;
        } else {
            throw std::runtime_error("mesh.json: unknown boundary type " + type);
        }
        if (!p.at("temperature").is_null()) {
            if (type == "wall") t.type = WALL_ISOTHERMAL;
            t.value = p.at("temperature");
        }
    }
}

} // namespace

CaseSetup load_case(const std::string& run_dir) {
    CaseSetup c;
    const json run  = read_json(run_dir + "/run.json", "nsflow-run");
    const json mesh = read_json(run_dir + "/mesh.json", "nsflow-mesh");

    c.nu = run.at("nu");            c.rho = run.at("density");
    c.U = run.at("velocity");       c.L = run.at("length");
    c.energy = run.at("energy");
    if (c.energy) {
        c.alpha = run.at("alpha");
        c.buoyancy = run.at("buoyancy");
        c.T_initial = run.at("initial_temperature");
        c.T_reference = run.at("reference_temperature");
    }
    c.dt = run.at("dt");            c.max_steps = run.at("max_steps");
    c.steady_tol = run.at("steady_tol");
    c.pressure_solver = run.at("pressure_solver");
    c.pressure_iteration_cap = run.at("pressure_iteration_cap");
    c.monitors = run.at("monitors").get<std::vector<std::string>>();
    if (!(c.dt > 0) || !(c.nu > 0) || c.max_steps < 1)
        throw std::runtime_error("run.json: dt, nu and max_steps must be positive");
    if (c.pressure_solver != "mic" && c.pressure_solver != "cg" && c.pressure_solver != "pcg")
        throw std::runtime_error("run.json: pressure_solver must be mic, cg or pcg");

    const auto x = mesh.at("x_faces").get<std::vector<double>>();
    const auto y = mesh.at("y_faces").get<std::vector<double>>();
    check_faces(x, mesh.at("nx"), "x_faces");
    check_faces(y, mesh.at("ny"), "y_faces");
    c.depth = mesh.at("depth");

    MeshConfig builder;
    builder.W_depth = c.depth;
    c.pMesh = MeshConfig::grid_from_faces(x, y, c.depth);
    c.uMesh = builder.generate_u_mesh(c.pMesh);
    c.vMesh = builder.generate_v_mesh(c.pMesh);
    // Velocities live on the faces of the pressure cells. The original meshes
    // place them at the centre of their own cell, which is off by a quarter of
    // a cell at the walls and slightly off wherever the cell size changes.
    if (!run.at("original_scheme").get<bool>()) {
        const int n = c.uMesh.N_cells_x;
        for (std::size_t k = 0; k < c.uMesh.cells.size(); ++k) c.uMesh.cells[k].x = x[k % n];
        for (std::size_t k = 0; k < c.vMesh.cells.size(); ++k)
            c.vMesh.cells[k].y = y[k / c.vMesh.N_cells_x];
    }
    GridData& g = c.pMesh;
    for (auto* side : { &g.bound_west, &g.bound_east, &g.bound_south, &g.bound_north })
        for (BoundaryFace& f : *side) f.type = WALL_ADIABATIC;
    g.bound_west_T = g.bound_west;   g.bound_east_T = g.bound_east;
    g.bound_south_T = g.bound_south; g.bound_north_T = g.bound_north;
    for (const json& p : mesh.at("patches")) {
        apply_patch(g, p, run.at("original_scheme"));
        c.has_outlet = c.has_outlet || p.at("type") == "outlet";
        c.patches.push_back({ p.at("name"), p.at("side"), p.at("first"), p.at("last") });
    }

    builder.build_connectivity(c.pMesh);
    builder.build_connectivity(c.uMesh);
    builder.build_connectivity(c.vMesh);

    g.solid_temperature.push_back(std::nan(""));   // index 0 is the fluid
    for (const json& s : mesh.at("solids")) {
        c.solids.push_back(s.at("name"));
        const json& T = s.at("temperature");
        g.solid_temperature.push_back(T.is_null() ? std::nan("") : T.get<double>());
    }
    std::size_t k = 0;
    for (const json& pair : mesh.at("cell_solid_rle")) {
        const int id = pair.at(0);
        const std::size_t n = pair.at(1);
        if (id < 0 || id > (int)c.solids.size() || n > g.cells.size() - k)
            throw std::runtime_error("mesh.json: invalid solid mask");
        for (std::size_t e = k + n; k < e; ++k) { g.cells[k].solid_id = id; g.cells[k].is_solid = id > 0; }
    }
    if (k != g.cells.size()) throw std::runtime_error("mesh.json: incomplete solid mask");
    if (!c.solids.empty()) MeshConfig::close_solid_interfaces(g);

    while (c.first_fluid_cell < g.num_active_nodes && g.cells[c.first_fluid_cell].is_solid)
        ++c.first_fluid_cell;
    if (c.first_fluid_cell == g.num_active_nodes) throw std::runtime_error("mesh.json: no fluid cells");
    return c;
}
