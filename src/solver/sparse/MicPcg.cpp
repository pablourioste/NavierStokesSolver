#include "solver/sparse/MicPcg.hpp"
#include <cmath>
#include <stdexcept>

MicPcg::MicPcg(const CSRMatrix& A) : A_(A), inv_d_(A.n) {
    constexpr double TAU = 0.97;     // 1 would be MIC, 0 plain IC; 1 can break down
    constexpr double SAFETY = 0.25;  // fall back to the matrix diagonal below this
    const int n = A.n;
    lower_.ptr.push_back(0);
    upper_.ptr.push_back(0);
    Vector upper_sum(n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int k = A.row_ptr[i]; k < A.row_ptr[i + 1]; ++k) {
            const int j = A.col_indices[k];
            if (j == i) continue;
            Part& part = j < i ? lower_ : upper_;
            part.col.push_back(j);
            part.val.push_back(A.values[k]);
            if (j > i) upper_sum[i] += A.values[k];
        }
        lower_.ptr.push_back((int)lower_.col.size());
        upper_.ptr.push_back((int)upper_.col.size());

        const double a = A.diagonal[i];
        if (!(a > 0.0)) throw std::runtime_error("MicPcg: the matrix diagonal must be positive");
        double d = a;
        for (int k = lower_.ptr[i]; k < lower_.ptr[i + 1]; ++k) {
            const int j = lower_.col[k];
            const double v = lower_.val[k];
            d -= v * inv_d_[j] * (v + TAU * (upper_sum[j] - v));
        }
        inv_d_[i] = 1.0 / (d < SAFETY * a ? a : d);
    }
}

void MicPcg::precondition(const Vector& r, Vector& z) const {
    const int n = A_.n;
    for (int i = 0; i < n; ++i) {
        double s = r[i];
        for (int k = lower_.ptr[i]; k < lower_.ptr[i + 1]; ++k) s -= lower_.val[k] * z[lower_.col[k]];
        z[i] = s * inv_d_[i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = 0.0;
        for (int k = upper_.ptr[i]; k < upper_.ptr[i + 1]; ++k) s += upper_.val[k] * z[upper_.col[k]];
        z[i] -= s * inv_d_[i];
    }
}

Vector MicPcg::solve(const Vector& b, const Vector& x0) {
    const int n = A_.n;
    Vector x = x0, r = subtract(b, multiply(A_, x0)), z(n), Ap(n);
    const double b_norm = std::sqrt(dot(b, b));
    const double tol = b_norm > 0.0 ? 1e-6 * b_norm : 1e-10;
    if (std::sqrt(dot(r, r)) < tol) return x;

    precondition(r, z);
    Vector p = z;
    double rz = dot(r, z);
    for (int iter = 0; iter < iteration_cap; ++iter) {
        double pAp = 0.0;
        for (int i = 0; i < n; ++i) {
            double s = 0.0;
            for (int k = A_.row_ptr[i]; k < A_.row_ptr[i + 1]; ++k) s += A_.values[k] * p[A_.col_indices[k]];
            Ap[i] = s;
            pAp += p[i] * s;
        }
        if (std::abs(pAp) < 1e-300) break;
        const double alpha = rz / pAp;
        double rr = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            rr += r[i] * r[i];
        }
        if (std::sqrt(rr) < tol) return x;
        precondition(r, z);
        const double rz_new = dot(r, z), beta = rz_new / rz;
        for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        rz = rz_new;
    }
    ++unconverged;
    return x;
}
