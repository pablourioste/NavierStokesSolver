#pragma once
#include "solver/sparse/solver_class_sparse.hpp"

// Conjugate gradients with a modified incomplete Cholesky preconditioner,
// MIC(0), for the pressure matrix: symmetric, positive diagonal, non-positive
// off-diagonals. The factor is computed once; the matrix must not change.
//
//   M = (D + L) D^-1 (D + L^T),  L = strict lower part of A
//
// Dropped fill-in is moved to the diagonal (weight TAU), which keeps the
// preconditioner accurate for the smooth error that Jacobi barely touches.
class MicPcg {
public:
    explicit MicPcg(const CSRMatrix& A);
    // Stops at ||r|| < 1e-6 ||b||, like CG and PCG.
    Vector solve(const Vector& b, const Vector& x0);
    long unconverged = 0;
    int  iteration_cap = 20000;

private:
    struct Part { std::vector<int> ptr, col; std::vector<double> val; };
    void precondition(const Vector& r, Vector& z) const;

    const CSRMatrix& A_;
    Part lower_, upper_;
    Vector inv_d_;
};
