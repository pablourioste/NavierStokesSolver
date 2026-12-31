#pragma once
#include "mesh/Grid.hpp"

// =============================================================================
// Tangential velocity condition seen by a velocity node next to a side.
//
//   fixed (walls, inlets): ghost = 2 value - inner, so the wall sees "value"
//   free  (symmetry, outlets): ghost = inner, so the normal gradient is zero
//
// Tangential nodes sit on the line between two boundary faces. A fixed face
// wins over a free one; two different fixed values are averaged by face width.
// =============================================================================
struct WallGhost {
    double value = 0.0;
    bool   free  = false;
    double ghost(double inner) const { return free ? inner : 2.0 * value - inner; }
};

inline double tangential_velocity(const BoundaryFace& f) {
    return f.type == WALL_FIXED_VALUE ? f.value : f.tangential;
}

// faces: coordinates of the n+1 lines along the side. Entry k of the result
// (k = 2..n) is the node on line k-1, between faces k-2 and k-1 (0-based).
inline std::vector<WallGhost> wall_ghosts(const std::vector<BoundaryFace>& side,
                                          const std::vector<double>& faces, int n) {
    std::vector<WallGhost> out(n + 2);
    if ((int)side.size() != n) return out;   // no conditions given: walls at rest
    for (int k = 2; k <= n; ++k) {
        const BoundaryFace &a = side[k - 2], &b = side[k - 1];
        const double ta = tangential_velocity(a), tb = tangential_velocity(b);
        WallGhost& g = out[k];
        if (a.free_tangential && b.free_tangential) g.free = true;
        else if (a.free_tangential) g.value = tb;
        else if (b.free_tangential) g.value = ta;
        else if (ta == tb) g.value = ta;
        else {
            const double wa = faces[k - 1] - faces[k - 2], wb = faces[k] - faces[k - 1];
            g.value = (wa * ta + wb * tb) / (wa + wb);
        }
    }
    return out;
}
