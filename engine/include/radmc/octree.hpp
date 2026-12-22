// Oct-tree grid (amr_style = 1): every cell of a regular base grid is the
// root of a tree whose nodes split in two along each active dimension. The
// Fortran tree is flattened by engine_export_grid (src/bridge); base cell i
// is node i, and the children of a node are contiguous, x fastest.
#pragma once

#include <radmc/grid.hpp>

namespace radmc {

struct Octree {
    RegularGrid   base;
    bool          active[3]; // amr_xdim, amr_ydim, amr_zdim
    const int    *child0;    // [node] first child, -1 for a leaf
    const int    *cell;  // [node] cell id of a leaf (leafindex - 1), else -1
    const int    *level; // [node] refinement level, 0 for base cells
    const int    *ixyzf; // [3 * node + d] position at its level (1-based)
    const int    *nbr;   // [6 * node + 2 * d + upper] face neighbour: same
                         // level or coarser, -1 at the edge of the grid
    const int    *node;  // [cell id] its leaf node

    // Bounds of node k: its base cell halved level times, which is how
    // amr_finegrid_xi is built, so they are bitwise the same
    RADMC_HD void bounds(int k, double lo[3], double hi[3]) const {
        for (int d = 0; d < 3; ++d) {
            int i = ixyzf[3 * k + d] - 1, l = active[d] ? level[k] : 0;
            lo[d] = base.xi[d][i >> l];
            hi[d] = base.xi[d][(i >> l) + 1];
            for (int s = l - 1; s >= 0; --s) {
                double mid = lo[d] + (hi[d] - lo[d]) * 0.5;
                if (i >> s & 1) lo[d] = mid;
                else hi[d] = mid;
            }
        }
    }

    RADMC_HD double volume(int k) const {
        double lo[3], hi[3];
        bounds(k, lo, hi);
        return base.volume(lo, hi);
    }

    // Leaf node below node k that contains grid coordinates p (amr_findcell)
    RADMC_HD int descend(int k, const double p[3]) const {
        double lo[3], hi[3];
        bounds(k, lo, hi);
        while (child0[k] >= 0) {
            int c = 0, stride = 1;
            for (int d = 0; d < 3; ++d) {
                if (!active[d]) continue;
                double mid = lo[d] + (hi[d] - lo[d]) * 0.5;
                bool   up  = (p[d] - lo[d]) / (hi[d] - lo[d]) > 0.5;
                if (up) lo[d] = mid;
                else hi[d] = mid;
                c      += up * stride;
                stride *= 2;
            }
            k = child0[k] + c;
        }
        return k;
    }

    // Leaf node below node k that a ray entering k through its face along
    // d (lower face if up is false) reaches at grid coordinates p:
    // amrray_find_subcell. Exactly on a child boundary it takes the lower
    // child and moves p down a tiny bit, as Fortran does.
    RADMC_HD int enter(int k, int d, bool up, double p[3]) const {
        // eps[d][e]: Fortran's offset for coordinate e when crossing along d
        constexpr double eps[3][3] = {
            {          0, 1.59283e-95, 1.25781e-95},
            {1.65934e-95,           0, 1.27404e-95},
            {1.04713e-95, 1.75498e-95,           0}
        };
        while (child0[k] >= 0) {
            double lo[3], hi[3];
            bounds(k, lo, hi);
            int c = 0, stride = 1;
            for (int e = 0; e < 3; ++e) {
                if (!active[e]) continue;
                bool         upper = up;
                const double xc    = 0.5 * (lo[e] + hi[e]); // amr_finegrid_xc
                if (e != d) {
                    upper = p[e] > xc;
                    if (p[e] == xc)
                        p[e] = p[e] - 1e-14 * (std::fabs(p[e]) + eps[d][e]);
                }
                c      += upper * stride;
                stride *= 2;
            }
            k = child0[k] + c;
        }
        return k;
    }

    // Cell containing the Cartesian point (x, y, z), or -1 outside the grid
    RADMC_HD int locate(double x, double y, double z) const {
        double p[3];
        base.coords(x, y, z, p);
        int k = base.locate_coords(p);
        return k < 0 ? -1 : cell[descend(k, p)];
    }
};

} // namespace radmc
