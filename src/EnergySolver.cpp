#include "EnergySolver.hpp"
#include <cmath>
#include <stdexcept>

EnergySolver::EnergySolver(const GridData& pMesh,
                           const GridData& uMesh,
                           const GridData& vMesh,
                           double alpha,
                           ConvectionScheme scheme)
    : pMesh_(pMesh), uMesh_(uMesh), vMesh_(vMesh),
      alpha_(alpha), scheme_(scheme)
{
    if (pMesh_.cells.empty())
        throw std::runtime_error(
            "EnergySolver: pMesh cells are empty. "
            "Call build_connectivity() before constructing EnergySolver.");
}

// ---------------------------------------------------------------------------
// tRHS — alpha*laplacian(theta) - (u.grad)theta at interior P cell (i,j)
//
// Diffusion: 2nd-order FD on the non-uniform P-grid with the ghost-cell image
//   method at walls (same scheme as DiffusionOperator):
//     isothermal: theta_ghost = 2*theta_wall - theta_P
//     adiabatic : theta_ghost = theta_P  (zero normal gradient)
//
// Convection: conservative FVM divergence of (u*theta) per unit volume. A
//   boundary face carries its own temperature (inlet) or the cell's (outlet);
//   nothing crosses walls.
// ---------------------------------------------------------------------------
double EnergySolver::tRHS(const Vector& T, const Vector& u, const Vector& v,
                          int i, int j) const
{
    const int N = pMesh_.N_cells_x;
    const int M = pMesh_.M_cells_y;

    const double T_P = T[pIdx(i, j)];
    const double x_P = pMesh_.cells[pIdx(i, j)].x;
    const double y_P = pMesh_.cells[pIdx(i, j)].y;

    // ---- neighbour across each face: fluid cell, side of the domain or solid ----
    struct Neighbour { double T, dist, T_face; };
    auto across = [&](bool edge, const std::vector<BoundaryFace>& side, int k,
                      int cell, double x, double x_n, double x_face) -> Neighbour {
        double T_wall;
        bool fixed;
        if (edge) {
            fixed  = !side.empty() && (side[k].type == WALL_ISOTHERMAL || side[k].type == INLET);
            T_wall = fixed ? side[k].value : T_P;
        } else {
            const InternalCell& n = pMesh_.cells[cell];
            if (!n.is_solid) return { T[cell], std::abs(x_n - x), T[cell] };
            T_wall = pMesh_.solid_temperature.empty() ? std::nan("")
                                                      : pMesh_.solid_temperature[n.solid_id];
            fixed  = !std::isnan(T_wall);
        }
        return { fixed ? 2.0 * T_wall - T_P : T_P, 2.0 * std::abs(x_face - x), fixed ? T_wall : T_P };
    };
    const Neighbour E = across(i == N, pMesh_.bound_east_T,  j - 1, pIdx(i + 1, j), x_P, pMesh_.x[i + 1], pMesh_.xvc[i]);
    const Neighbour W = across(i == 1, pMesh_.bound_west_T,  j - 1, pIdx(i - 1, j), x_P, pMesh_.x[i - 1], pMesh_.xvc[i - 1]);
    const Neighbour No = across(j == M, pMesh_.bound_north_T, i - 1, pIdx(i, j + 1), y_P, pMesh_.y[j + 1], pMesh_.yvc[j]);
    const Neighbour So = across(j == 1, pMesh_.bound_south_T, i - 1, pIdx(i, j - 1), y_P, pMesh_.y[j - 1], pMesh_.yvc[j - 1]);
    const double T_E = E.T, T_W = W.T, T_N = No.T, T_S = So.T;
    const double dx_e = E.dist, dx_w = W.dist, dy_n = No.dist, dy_s = So.dist;

    const double d2T_dx2 = 2.0 / (dx_e + dx_w) * ((T_E - T_P) / dx_e - (T_P - T_W) / dx_w);
    const double d2T_dy2 = 2.0 / (dy_n + dy_s) * ((T_N - T_P) / dy_n - (T_P - T_S) / dy_s);
    const double diff = alpha_ * (d2T_dx2 + d2T_dy2);

    // ---- Convection: conservative flux through the four faces ----
    // Face-normal velocities are the staggered velocities directly.
    const double u_e = u[uIdx(i+1, j)];  // east  face
    const double u_w = u[uIdx(i,   j)];  // west  face
    const double v_n = v[vIdx(i, j+1)];  // north face
    const double v_s = v[vIdx(i, j  )];  // south face

    const double Se = pMesh_.Se[i][j];
    const double Sw = pMesh_.Sw[i][j];
    const double Sn = pMesh_.Sn[i][j];
    const double Ss = pMesh_.Ss[i][j];
    const double Vol = pMesh_.V[i][j];

    // Interior faces: central or upwind value. Boundary faces: their own value.
    const bool cds = scheme_ == ConvectionScheme::CDS;
    auto face = [&](bool edge, const Neighbour& n, bool outflow) {
        if (edge) return n.T_face;
        return cds ? 0.5 * (T_P + n.T) : outflow ? T_P : n.T;
    };
    const double Fe = u_e * face(i == N, E,  u_e >= 0.0) * Se;
    const double Fw = u_w * face(i == 1, W,  u_w <  0.0) * Sw;
    const double Fn = v_n * face(j == M, No, v_n >= 0.0) * Sn;
    const double Fs = v_s * face(j == 1, So, v_s <  0.0) * Ss;

    const double conv = (Fe - Fw + Fn - Fs) / Vol;

    return diff - conv;
}

// ---------------------------------------------------------------------------
// advance — Adams-Bashforth 2 (Euler on first call). Forward-Euler-style
// buffering: the whole RHS is computed from T^n before any update so node
// updates do not pollute neighbours within a step.
// ---------------------------------------------------------------------------
void EnergySolver::advance(Vector& T, const Vector& u, const Vector& v, double dt)
{
    const int N = pMesh_.N_cells_x;
    const int M = pMesh_.M_cells_y;

    Vector rhs(T.size(), 0.0);
    for (int j = 1; j <= M; ++j)
        for (int i = 1; i <= N; ++i)
            if (!pMesh_.cells[pIdx(i, j)].is_solid)
                rhs[pIdx(i, j)] = tRHS(T, u, v, i, j);

    if (first_step_) {
        for (std::size_t k = 0; k < T.size(); ++k) T[k] += dt * rhs[k];
        first_step_ = false;
    } else {
        for (std::size_t k = 0; k < T.size(); ++k)
            T[k] += dt * (1.5 * rhs[k] - 0.5 * rhs_old_[k]);
    }
    rhs_old_ = std::move(rhs);
}
