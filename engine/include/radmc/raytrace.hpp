// Ray stepping from cell to cell: amrray_find_next_location_cart
// (amrray_module), for Cartesian regular grids and oct-trees. Stars as
// spheres are added later.
#pragma once

#include <radmc/octree.hpp>

namespace radmc {

struct RayState {
    double pos[3], dir[3]; // dir is a unit vector
    int    cell;           // current cell, -1 outside the grid
};

// Result of one step. The ray state then holds the new position and the
// next cell (-1: the ray has left the grid or never enters it).
struct RayStep {
    double ds;     // distance travelled
    int    icross; // amrray_icross: face crossed, 1..6 = x-, x+, y-, y+, z-, z+
                   // leaving the cell, -1..-6 entering the grid there, 0 none
    int    nudges; // moves off a cell corner (see max_corner_nudges)
};

// On a corner (two faces at the same distance) Fortran moves the ray by
// tiny * (|x| + eps) towards the cell centre until the tie breaks. For |x|
// much smaller than the face coordinates that move changes nothing and
// Fortran loops forever; after this many tries the engine moves by tiny *
// cell width instead.
inline constexpr int max_corner_nudges = 16;

// What the stepper needs of a grid, in nodes: a regular grid's nodes are
// its cells; an oct-tree's are its tree nodes (base cell i is node i).
struct RegularNodes {
    RegularGrid   g;
    RADMC_HD int  node(int cell) const { return cell; }
    RADMC_HD int  cell(int k) const { return k; }
    RADMC_HD void index(int k, int i[3]) const {
        i[0] = k % g.n[0], i[1] = k / g.n[0] % g.n[1],
        i[2] = k / (g.n[0] * g.n[1]);
    }
    RADMC_HD void bounds(int k, double lo[3], double hi[3]) const {
        int i[3];
        index(k, i);
        for (int d = 0; d < 3; ++d)
            lo[d] = g.xi[d][i[d]], hi[d] = g.xi[d][i[d] + 1];
    }
    RADMC_HD int neighbour(int k, int d, bool up) const {
        int i[3];
        index(k, i);
        i[d] += up ? 1 : -1;
        return i[d] < 0 || i[d] >= g.n[d]
                   ? -1
                   : i[0] + g.n[0] * (i[1] + g.n[1] * i[2]);
    }
    RADMC_HD int enter(int k, int, bool, double *) const { return k; }
};

struct TreeNodes {
    Octree        t;
    RADMC_HD int  node(int cell) const { return t.node[cell]; }
    RADMC_HD int  cell(int k) const { return t.cell[k]; }
    RADMC_HD void bounds(int k, double lo[3], double hi[3]) const {
        t.bounds(k, lo, hi);
    }
    RADMC_HD int neighbour(int k, int d, bool up) const {
        return t.nbr[6 * k + 2 * d + up];
    }
    RADMC_HD int enter(int k, int d, bool up, double p[3]) const {
        return t.enter(k, d, up, p);
    }
};

// Moves the ray to the next cell face, but at most dsend: one call of
// amrray_find_next_location_cart, with the same arithmetic.
template <class Nodes>
RADMC_HD RayStep next_crossing_cart(const Nodes &m,
    const RegularGrid                           &g,
    RayState                                    &r,
    double                                       dsend) {
    double       *p = r.pos;
    const double *u = r.dir;
    if (r.cell < 0) { // outside: enter through the first face it hits
        for (int d = 0; d < 3; ++d) {
            for (int up = 0; up < 2; ++up) {
                const double face = g.xi[d][up ? g.n[d] : 0];
                if (up ? !(p[d] > face && u[d] < 0)
                       : !(p[d] < face && u[d] > 0))
                    continue;
                const double fact = (face - p[d]) / u[d];
                double       t[3];
                bool         hits = true;
                for (int e = 0; e < 3; ++e) {
                    if (e == d) continue;
                    t[e] = p[e] + fact * u[e];
                    hits =
                        hits && t[e] >= g.xi[e][0] && t[e] <= g.xi[e][g.n[e]];
                }
                if (!hits) continue;
                if (fact > dsend) {
                    for (int e = 0; e < 3; ++e) p[e] = p[e] + dsend * u[e];
                    return {dsend, 0, 0};
                }
                int i[3];
                for (int e = 0; e < 3; ++e) {
                    if (e == d) {
                        p[e] = face;
                        i[e] = up ? g.n[e] - 1 : 0;
                    } else { // amrhunt; on the grid's edge Fortran stops
                        p[e] = t[e];
                        i[e] = find_cell(g.xi[e], g.n[e], p[e]);
                        i[e] = i[e] < 0         ? 0
                               : i[e] >= g.n[e] ? g.n[e] - 1
                                                : i[e];
                    }
                }
                const int k = i[0] + g.n[0] * (i[1] + g.n[1] * i[2]);
                r.cell      = m.cell(m.enter(k, d, up, p));
                return {fact, -(2 * d + 1 + up), 0};
            }
        }
        return {0, 0, 0}; // misses the grid
    }
    const int k = m.node(r.cell);
    double    lo[3], hi[3], ds[3];
    m.bounds(k, lo, hi);
    int nudges = 0;
    for (;; ++nudges) {
        for (int d = 0; d < 3; ++d)
            ds[d] = u[d] > 0   ? (hi[d] - p[d]) / u[d]
                    : u[d] < 0 ? (lo[d] - p[d]) / u[d]
                               : 1e99;
        const double tiny = 1e-14;
        int          d    = -1;
        double       eps;
        if (ds[0] == ds[1] && ds[0] != 1e99 && ds[2] >= ds[0])
            d = 0, eps = 2.03105e-95;
        else if (ds[0] == ds[2] && ds[0] != 1e99 && ds[1] >= ds[2])
            d = 0, eps = 2.25671e-95;
        else if (ds[1] == ds[2] && ds[1] != 1e99 && ds[0] >= ds[1])
            d = 1, eps = 2.55931e-95;
        if (d < 0) break;
        const double h = nudges < max_corner_nudges
                             ? tiny * (std::fabs(p[d]) + eps)
                             : tiny * (hi[d] - lo[d]);
        p[d] = p[d] < 0.5 * (lo[d] + hi[d]) ? p[d] + h
                                            : p[d] - h; // amr_finegrid_xc
    }
    const int d =
        ds[0] < ds[1] ? (ds[0] < ds[2] ? 0 : 2) : (ds[1] < ds[2] ? 1 : 2);
    const double s = ds[d];
    if (s > dsend) { // stops inside the cell
        for (int e = 0; e < 3; ++e) p[e] = p[e] + dsend * u[e];
        return {dsend, 0, nudges};
    }
    const bool up = u[d] > 0;
    for (int e = 0; e < 3; ++e)
        p[e] = e == d ? (up ? hi[e] : lo[e]) : p[e] + s * u[e];
    const int next = m.neighbour(k, d, up);
    if (next < 0) {
        r.cell = -1;
        return {s, 2 * d + 1 + up, nudges};
    }
    const int leaf =
        m.enter(next, d, !up, p); // a finer cell: Fortran's icross < 0
    r.cell = m.cell(leaf);
    return {s, leaf == next ? 2 * d + 1 + up : -(2 * d + 2 - up), nudges};
}

RADMC_HD RayStep next_crossing_cart(const RegularGrid &g,
    RayState                                          &r,
    double                                             dsend) {
    return next_crossing_cart(RegularNodes{g}, g, r, dsend);
}

RADMC_HD RayStep next_crossing_cart(const Octree &t,
    RayState                                     &r,
    double                                        dsend) {
    return next_crossing_cart(TreeNodes{t}, t.base, r, dsend);
}

} // namespace radmc
