#pragma once
#include <string>
#include <vector>

// =============================================================================
// Staggered Cartesian grid. The mesher (python/nsflow) decides the face
// coordinates; this file only derives what the operators need from them.
//
// Indices i = 1..N, j = 1..M are 1-based; cell (i,j) lies between xvc[i-1] and
// xvc[i]. Cells are stored row by row from the south.
// =============================================================================

struct InternalCell {
    double x, y;   // where the unknown of the cell lives
    double Vol;
    // Neighbour cells (-1 across a boundary) and boundary flags. The interface
    // between fluid and solid counts as a boundary from both sides.
    int n_east = -1, n_west = -1, n_north = -1, n_south = -1;
    bool bc_east = true, bc_west = true, bc_north = true, bc_south = true;
    bool is_solid = false;
    int  solid_id = 0;   // 0 = fluid, k = k-th solid of the case
};

enum BCType {
    WALL_ADIABATIC,      // wall at rest; adiabatic in the bound_*_T lists
    WALL_FIXED_VALUE,    // moving wall
    INLET,
    OUTLET,
    SYMMETRY,
    WALL_ISOTHERMAL      // bound_*_T lists only
};

struct BoundaryFace {
    BCType type  = WALL_ADIABATIC;
    double value = 0.0;             // wall speed, normal inlet velocity or temperature
    double tangential = 0.0;        // tangential velocity of an inlet
    bool   free_tangential = false; // zero normal gradient of the tangential velocity
    // Outlet whose velocity is corrected by the pressure like any other face.
    // The original scheme copies the neighbour instead.
    bool   projected = false;
};

struct GridData {
    int N_cells_x = 0, M_cells_y = 0;
    int num_active_nodes = 0;                 // N * M
    std::vector<double> xvc, yvc;             // faces, plus a spare copy of the last one
    std::vector<double> x, y;                 // cell centres, with a ghost at both ends
    std::vector<std::vector<double>> V, Se, Sw, Sn, Ss;   // volume and face areas [i][j]
    std::vector<InternalCell> cells;
    std::vector<int> id_to_i, id_to_j;

    // One entry per face of each side, for velocity and for temperature.
    std::vector<BoundaryFace> bound_west, bound_east, bound_south, bound_north;
    std::vector<BoundaryFace> bound_west_T, bound_east_T, bound_south_T, bound_north_T;

    std::vector<double> solid_temperature;    // by solid_id; NaN = adiabatic surface
};

// Pressure grid from its face coordinates. All sides start as walls at rest.
GridData pressure_grid(const std::vector<double>& x_faces,
                       const std::vector<double>& y_faces, double depth);

// Grids of u (N+1 x M) and v (N x M+1). Each velocity sits on a face of the
// pressure cells. With original_positions it sits at the centre of its own cell
// instead, as in the first version of the solver.
GridData u_grid(const GridData& p, double depth, bool original_positions);
GridData v_grid(const GridData& p, double depth, bool original_positions);

// Closes every fluid/solid interface after the solid cells are flagged.
void close_solid_interfaces(GridData& p);
