#include "mesh/Grid.hpp"

namespace {

// Neighbours and index maps of a rectangular block of cells.
void connect(GridData& g) {
    const int N = g.N_cells_x, M = g.M_cells_y;
    g.num_active_nodes = N * M;
    g.id_to_i.resize(N * M);
    g.id_to_j.resize(N * M);
    for (int j = 1, k = 0; j <= M; ++j)
        for (int i = 1; i <= N; ++i, ++k) {
            InternalCell& c = g.cells[k];
            g.id_to_i[k] = i;
            g.id_to_j[k] = j;
            c.bc_east  = i == N;  c.n_east  = c.bc_east  ? -1 : k + 1;
            c.bc_west  = i == 1;  c.n_west  = c.bc_west  ? -1 : k - 1;
            c.bc_north = j == M;  c.n_north = c.bc_north ? -1 : k + N;
            c.bc_south = j == 1;  c.n_south = c.bc_south ? -1 : k - N;
        }
}

void fill_cells(GridData& g, double depth) {
    for (int j = 1; j <= g.M_cells_y; ++j)
        for (int i = 1; i <= g.N_cells_x; ++i) {
            InternalCell c;
            c.x = (g.xvc[i - 1] + g.xvc[i]) / 2.0;
            c.y = (g.yvc[j - 1] + g.yvc[j]) / 2.0;
            c.Vol = (g.xvc[i] - g.xvc[i - 1]) * (g.yvc[j] - g.yvc[j - 1]) * depth;
            g.cells.push_back(c);
        }
}

// Cell centres of n cells, with mirror images beyond both ends.
std::vector<double> centres(const std::vector<double>& faces, int n) {
    std::vector<double> x(n + 2);
    for (int i = 1; i <= n; ++i) x[i] = (faces[i] + faces[i - 1]) / 2.0;
    x[0]     = 2.0 * faces[0] - x[1];
    x[n + 1] = 2.0 * faces[n] - x[n];
    return x;
}

// Limits of the staggered cells: the walls and the pressure-cell centres.
std::vector<double> staggered_faces(const std::vector<double>& faces, int n) {
    std::vector<double> out{ faces[0] };
    for (int i = 1; i <= n; ++i) out.push_back((faces[i] + faces[i - 1]) / 2.0);
    out.push_back(faces[n]);
    return out;
}

} // namespace

GridData pressure_grid(const std::vector<double>& x_faces,
                       const std::vector<double>& y_faces, double depth) {
    GridData g;
    const int N = g.N_cells_x = static_cast<int>(x_faces.size()) - 1;
    const int M = g.M_cells_y = static_cast<int>(y_faces.size()) - 1;
    g.xvc = x_faces;  g.xvc.push_back(x_faces.back());
    g.yvc = y_faces;  g.yvc.push_back(y_faces.back());
    g.x = centres(g.xvc, N);
    g.y = centres(g.yvc, M);

    for (auto* a : { &g.Se, &g.Sw, &g.Sn, &g.Ss, &g.V })
        a->assign(N + 2, std::vector<double>(M + 2, 0.0));
    for (int j = 1; j <= M; ++j)
        for (int i = 1; i <= N; ++i) {
            const double dx = g.xvc[i] - g.xvc[i - 1], dy = g.yvc[j] - g.yvc[j - 1];
            g.Se[i][j] = g.Sw[i][j] = dy * depth;
            g.Sn[i][j] = g.Ss[i][j] = dx * depth;
            g.V[i][j]  = dx * dy * depth;
        }

    g.bound_west.resize(M);   g.bound_east.resize(M);
    g.bound_south.resize(N);  g.bound_north.resize(N);
    g.bound_west_T  = g.bound_west;   g.bound_east_T  = g.bound_east;
    g.bound_south_T = g.bound_south;  g.bound_north_T = g.bound_north;

    fill_cells(g, depth);
    connect(g);
    return g;
}

GridData u_grid(const GridData& p, double depth, bool original_positions) {
    GridData g;
    g.N_cells_x = p.N_cells_x + 1;
    g.M_cells_y = p.M_cells_y;
    g.xvc = staggered_faces(p.xvc, p.N_cells_x);
    g.yvc = p.yvc;
    fill_cells(g, depth);
    connect(g);
    if (!original_positions)
        for (int k = 0; k < g.num_active_nodes; ++k) g.cells[k].x = p.xvc[g.id_to_i[k] - 1];
    return g;
}

GridData v_grid(const GridData& p, double depth, bool original_positions) {
    GridData g;
    g.N_cells_x = p.N_cells_x;
    g.M_cells_y = p.M_cells_y + 1;
    g.xvc = p.xvc;
    g.yvc = staggered_faces(p.yvc, p.M_cells_y);
    fill_cells(g, depth);
    connect(g);
    if (!original_positions)
        for (int k = 0; k < g.num_active_nodes; ++k) g.cells[k].y = p.yvc[g.id_to_j[k] - 1];
    return g;
}

void close_solid_interfaces(GridData& p) {
    auto differ = [&](const InternalCell& c, int n) {
        return n >= 0 && p.cells[n].is_solid != c.is_solid;
    };
    for (InternalCell& c : p.cells) {
        if (differ(c, c.n_east))  { c.bc_east  = true; c.n_east  = -1; }
        if (differ(c, c.n_west))  { c.bc_west  = true; c.n_west  = -1; }
        if (differ(c, c.n_north)) { c.bc_north = true; c.n_north = -1; }
        if (differ(c, c.n_south)) { c.bc_south = true; c.n_south = -1; }
    }
}
