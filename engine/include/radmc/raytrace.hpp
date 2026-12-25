// Ray stepping from cell to cell, for regular grids and oct-trees:
// amrray_find_next_location_cart and _spher (amrray_module), with stars
// as spheres, and the maxdeltasina limit.
#pragma once

#include <radmc/octree.hpp>
#include <radmc/table.hpp>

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
    int    sphere = 0;     // amrray_ispherehit: star isph * (-1 entering,
                           // +1 leaving); the ray then stays where it is
    bool   maxphi = false; // shortened by maxdeltasina (hitmaxphi): not
                           // arrived
    bool   missed = false; // Cartesian, from outside: misses the grid (not
                           // moved; Fortran's arrived, even with a sphere)
};

// Stars as spheres: amrray_find_crossing_with_sphere. The ray's crossing
// with the sphere (centre c, radius rs) within ds_end: hit -1 entering, +1
// leaving, 0 none. Starts farther than 1e3 rs first move that distance
// along the ray, for precision. With a mirror the sphere's image below the
// equator is tested too, and as in Fortran its distance replaces ds
// whenever it has a solution, hit or not.
struct SphereHit {
    double ds;
    int    hit;
};

RADMC_HD SphereHit sphere_crossing(const double p[3],
    const double                                u[3],
    const double                                c[3],
    double                                      rs,
    double                                      ds_end,
    bool                                        mirror) {
    SphereHit h{1e99, 0};
    auto      take = [&](double ds, int hit) {
        h.ds = ds;
        if (ds > 0 && ds < ds_end) h.hit = hit;
    };
    for (int m = 0; m < (mirror ? 2 : 1); ++m) {
        const double dx = p[0] - c[0], dy = p[1] - c[1];
        const double dz = m ? p[2] + c[2] : p[2] - c[2];
        const double rr = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (rr > 1e3 * rs) { // far: outside, so the nearer solution
            const double xx = dx + rr * u[0], yy = dy + rr * u[1];
            const double zz  = dz + rr * u[2];
            const double xdd = xx * u[0] + yy * u[1] + zz * u[2];
            const double det =
                xdd * xdd + rs * rs - (xx * xx + yy * yy + zz * zz);
            if (det > 0) take(-xdd - std::sqrt(det) + rr, -1);
            continue;
        }
        const double xdd = dx * u[0] + dy * u[1] + dz * u[2];
        const double det = xdd * xdd + rs * rs - (dx * dx + dy * dy + dz * dz);
        if (!(det > 0)) continue;
        if (xdd < -1e-14 * rr) { // inward: leaving if (about) inside
            if (rr < 1.000000000001 * rs) take(-xdd + std::sqrt(det), 1);
            else take(-xdd - std::sqrt(det), -1);
        } else if (rr < 0.999999999999 * rs) take(-xdd + std::sqrt(det), 1);
    }
    return h;
}

// Stars as spheres, as amrray_install_spheres leaves them (exported):
// s(0..4, isph) = radius, centre, outside the grid (0/1); idx(cell) = 0 no
// sphere in the cell, isph (1-based) one, -1 several. idx absent: none in
// the grid. Default: no spheres.
struct Spheres {
    TableView<double> s;
    TableView<int>    idx;
    RADMC_HD int      n() const { return int(s.n1); }
    // Those (partly) outside the grid, for a ray outside it: ds0, the hit
    RADMC_HD int      outside(const double p[3],
        const double                  u[3],
        double                       &ds0,
        bool                          mirror) const {
        int hit = 0;
        for (int k = 0; k < n(); ++k) {
            if (s(4, k) == 0) continue;
            const SphereHit h =
                sphere_crossing(p, u, &s(1, k), s(0, k), ds0, mirror);
            if (h.hit) hit = (k + 1) * h.hit, ds0 = h.ds;
        }
        return hit;
    }
    // Those in the cell (no mirror image, as in Fortran), before ds
    RADMC_HD int
    in_cell(int cell, const double p[3], const double u[3], double &ds) const {
        if (idx.a == nullptr || idx(cell) == 0) return 0;
        const int i = idx(cell), k0 = i > 0 ? i - 1 : 0, k1 = i > 0 ? i : n();
        int       hit = 0;
        for (int k = k0; k < k1; ++k) {
            const SphereHit h =
                sphere_crossing(p, u, &s(1, k), s(0, k), ds, false);
            if (h.hit) hit = (k + 1) * h.hit, ds = h.ds;
        }
        return hit;
    }
};

// On a corner (two faces at the same distance) Fortran moves the ray by
// tiny * (|x| + eps) towards the cell centre until the tie breaks. For |x|
// much smaller than the face coordinates that takes many moves (~2e4 for
// |x| = 5e6 next to faces at 1e13: rays near a plane x = 0), and at x = 0
// Fortran loops forever. The engine makes the same moves up to this many,
// then moves by tiny * cell width instead.
inline constexpr int max_corner_nudges = 1 << 20;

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
        if (g.cyclic[d]) i[d] = (i[d] + g.n[d]) % g.n[d]; // phi
        return i[d] < 0 || i[d] >= g.n[d]
                   ? -1
                   : i[0] + g.n[0] * (i[1] + g.n[1] * i[2]);
    }
    RADMC_HD int enter(int k, int, bool, double *) const { return k; }
    // Index along d at the node's level (0-based) and the level
    RADMC_HD int fine(int k, int d, int &level) const {
        int i[3];
        index(k, i);
        level = 0;
        return i[d];
    }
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
    RADMC_HD int fine(int k, int d, int &level) const {
        level = t.level[k];
        return t.ixyzf[3 * k + d] - 1;
    }
};

// Moves the ray to the next cell face, but at most dsend: one call of
// amrray_find_next_location_cart, with the same arithmetic.
template <class Nodes>
RADMC_HD RayStep next_crossing_cart(const Nodes &m,
    const RegularGrid                           &g,
    RayState                                    &r,
    double                                       dsend,
    const Spheres                               &sp) {
    double       *p = r.pos;
    const double *u = r.dir;
    if (r.cell < 0) {      // outside: enter through the first face it hits
        double ds0 = 1e99; // or hit a star first, before dsend
        int    sph = sp.outside(p, u, ds0, false);
        if (ds0 > dsend) sph = 0, ds0 = 1e99;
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
                if (sph && fact > ds0 && fact <= dsend) {
                    for (int e = 0; e < 3; ++e) p[e] = p[e] + ds0 * u[e];
                    return {ds0, 0, 0, sph};
                }
                if (fact > dsend) { // even past a star before dsend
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
        return {0, 0, 0, sph, false, true}; // misses the grid (not moved)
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
    double    s   = ds[d];
    const int sph = sp.in_cell(r.cell, p, u, s); // a star before the face
    if (s > dsend) { // stops inside the cell (a star hit stays flagged)
        for (int e = 0; e < 3; ++e) p[e] = p[e] + dsend * u[e];
        return {dsend, 0, nudges, sph};
    }
    if (sph) {
        for (int e = 0; e < 3; ++e) p[e] = p[e] + s * u[e];
        return {s, 0, nudges, sph};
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
    double                                             dsend,
    const Spheres                                     &sp = {}) {
    return next_crossing_cart(RegularNodes{g}, g, r, dsend, sp);
}

RADMC_HD RayStep next_crossing_cart(const Octree &t,
    RayState                                     &r,
    double                                        dsend,
    const Spheres                                &sp = {}) {
    return next_crossing_cart(TreeNodes{t}, t.base, r, dsend, sp);
}

// phi of (x, y) in [0, 2 pi], as Fortran computes it everywhere
RADMC_HD double phi_of(double x, double y) {
    const double pi = 3.14159265358979323846264338328, pihalf = pi / 2;
    if (x == 0) return y >= 0 ? pihalf : 3 * pihalf;
    double f = std::atan(y / x);
    if (x > 0) return y < 0 ? f + 2 * pi : f;
    return f + pi;
}

// r, theta, phi of a Cartesian point: amr_xyz_to_rthphi
RADMC_HD void rthphi(const double x[3], double q[3]) {
    const double pihalf = 3.14159265358979323846264338328 / 2;
    q[0]                = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    q[1] = x[2] == 0 ? pihalf : std::acos(x[2] / (q[0] + 1e-199));
    q[2] = phi_of(x[0], x[1]);
}

// What the spherical stepper needs beyond the grid, as amrray_initialize
// leaves it (exported, so that host and device use the same bits): sin^2
// and cos^2 of the theta interfaces (1: nearer the pole, 2: nearer the
// equator) and sin, cos of the phi interfaces, as (fine index, level), and
// the same for the edges of the grid.
struct SpherFaces {
    TableView<double> sintsq1, sintsq2, costsq1, costsq2;
    TableView<double> sinp1, sinp2, cosp1, cosp2;
    TableView<double> edges; // RADMC_TABLE_RAY_EDGES (amr_ydim, amr_zdim last)
};

// Spherical grids: one call of amrray_find_next_location_spher, with the
// same arithmetic. Fortran does not return the distance (its callers take
// it from the positions, so must the engine's); ds is the step along the ray.
// maxdeltasina > 0: its limit on the angle of a step inside a cell, seen
// from the origin.
template <class Nodes>
RADMC_HD RayStep next_crossing_spher(const Nodes &m,
    const RegularGrid                            &g,
    const SpherFaces                             &f,
    RayState                                     &r,
    double                                        dsend,
    const Spheres                                &sp,
    double                                        maxdeltasina) {
    const double pi = 3.14159265358979323846264338328, pihalf = pi / 2;
    const double twopi = 2 * pi, tiny = 1e-14, small = 1e-12;
    const double shift = 5.0 * 1e-12; // margin * small
    double      *p = r.pos, *u = r.dir;
    const bool   ydim = f.edges(12) != 0, zdim = f.edges(13) != 0;
    // Mirror at the equator: rays stay at z >= 0 (at z = 0 going up), so a
    // ray below it is reflected, its theta too
    const bool   mirror  = f.edges(11) != 0;
    auto         reflect = [&](double *th) {
        if (!mirror) return;
        if (p[2] == 0) u[2] = std::fabs(u[2]);
        else if (p[2] < 0) {
            p[2] = -p[2], u[2] = -u[2];
            if (th) *th = pi - *th;
        }
    };
    const double *xr = g.xi[0], *xt = g.xi[1], *xp = g.xi[2];
    const int     nr = g.n[0], nt = g.n[1], np = g.n[2];
    const double  r02      = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    const double  r0       = std::sqrt(r02);
    const double  x0dotdir = p[0] * u[0] + p[1] * u[1] + p[2] * u[2];
    auto          at       = [&](double s, double x[3]) {
        for (int e = 0; e < 3; ++e) x[e] = p[e] + s * u[e];
    };
    auto cell_of = [&](int d, double x) { // amrhunt, clamped (cyclic phi)
        int i = find_cell(g.xi[d], g.n[d], x);
        if (i >= g.n[d]) return g.cyclic[d] ? 0 : g.n[d] - 1;
        if (i < 0) return g.cyclic[d] ? g.n[d] - 1 : 0;
        return i;
    };
    auto series = [](double pb, double pabc, double pa, double s00) {
        const double p2 = pabc * pabc;
        return -0.5 * pb *
                   (0.5 * pabc + 0.125 * pabc * pabc + 0.0625 * (p2 * pabc) +
                       0.0390625 * (p2 * p2)) /
                   pa +
               s00;
    };
    if (r.cell < 0) { // outside the grid: the first of its faces hit
        const double s00 = x0dotdir >= 0 ? 0 : r0;
        double       x00[3];
        for (int e = 0; e < 3; ++e)
            x00[e] = x0dotdir >= 0 ? p[e] : p[e] + s00 * u[e];
        const double x00dotdir = x00[0] * u[0] + x00[1] * u[1] + x00[2] * u[2];
        const double r002 = x00[0] * x00[0] + x00[1] * x00[1] + x00[2] * x00[2];
        const double r00  = std::sqrt(r002);
        bool         val_t = ydim, val_p = zdim && !g.cyclic[2];
        double dv[3] = {p[0] - r0 * u[0], p[1] - r0 * u[1], p[2] - r0 * u[2]};
        if (r00 < tiny * r0 || dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2] <
                                   (tiny * r0) * (tiny * r0))
            val_t = val_p = false; // through the origin, or radial
        // Each face: distance, entry point, its r, theta, phi
        // with a mirror the lower theta edge is the reflected upper one
        bool   val[6] = {true, true, val_t, val_t && !mirror, val_p, val_p};
        double ds[6], x[6][3], q[6][3];
        const double tmax     = mirror ? pi - xt[0] : xt[nt];
        auto         theta_ok = [&](double th) {
            return !(th <= xt[0] - tiny || th >= tmax + tiny);
        };
        auto phi_ok = [&](double ph) {
            return !zdim || g.cyclic[2] ||
                   !(ph < xp[0] - tiny || ph > xp[np] + tiny);
        };
        auto r_ok = [&](double rr) {
            return !(rr < xr[0] * 0.99999999999999 ||
                     rr > xr[nr] * 1.00000000000001);
        };
        for (int s = 0; s < 2; ++s) { // r_in from inside, r_out from outside
            const double rr = xr[s ? nr : 0], r2 = rr * rr;
            const double det = x00dotdir * x00dotdir + r2 - r002;
            if (s == 0)
                ds[0] = det <= 0 ? -1e99 : -x00dotdir + std::sqrt(det) + s00;
            else
                ds[1] = det > 0 && x0dotdir < 0 && r2 <= r02
                            ? -x00dotdir - std::sqrt(det) + s00
                            : -1e99;
            if (s == 0 ? ds[0] <= 0 : ds[1] < 0) {
                val[s] = false;
                continue;
            }
            at(ds[s], x[s]);
            q[s][0] = rr;
            q[s][1] = std::acos(x[s][2] / rr);
            q[s][2] = phi_of(x[s][0], x[s][1]);
            val[s]  = theta_ok(q[s][1]) && phi_ok(q[s][2]);
        }
        for (int s = 0; s < 2; ++s) { // theta: the cones of the grid's edges
            const int c = 2 + s;
            if (!val[c]) continue;
            const double sn = f.edges(s), cs = f.edges(2 + s);
            const double sgn = f.edges(8 + s), st2 = sn * sn, ct2 = cs * cs;
            const double pa =
                ct2 * (u[0] * u[0] + u[1] * u[1]) - st2 * (u[2] * u[2]);
            const double pb  = 2 * ct2 * (u[0] * x00[0] + u[1] * x00[1]) -
                               2 * st2 * u[2] * x00[2];
            const double pc  = ct2 * (x00[0] * x00[0] + x00[1] * x00[1]) -
                               st2 * (x00[2] * x00[2]);
            const double det = pb * pb - 4 * pa * pc;
            if (det <= 0) {
                val[c] = false;
                continue;
            }
            const double sdet = std::sqrt(det), pabc = 4 * pa * pc / (pb * pb);
            auto         minus = [&] { // root -(pb - sdet) / 2pa
                return std::fabs(pabc) > 1e-4 || pb < 0
                           ? -0.5 * (pb - sdet) / pa + s00
                           : series(pb, pabc, pa, s00);
            };
            auto plus = [&] {
                return std::fabs(pabc) > 1e-4 || pb > 0
                           ? -0.5 * (pb + sdet) / pa + s00
                           : series(pb, pabc, pa, s00);
            };
            auto bad = [&](double t) {
                return t <= 0 || (p[2] + t * u[2]) * sgn < 0;
            };
            const bool inward = u[0] * p[0] + u[1] * p[1] <= 0;
            if ((s == 0 || f.edges(10) != 0) && inward) {
                ds[c]  = minus();
                val[c] = !bad(ds[c]);
            } else {
                ds[c] = plus();
                if (bad(ds[c])) {
                    ds[c]  = minus();
                    val[c] = !bad(ds[c]);
                }
            }
            if (!val[c]) continue;
            at(ds[c], x[c]);
            q[c][0] = std::sqrt(
                x[c][0] * x[c][0] + x[c][1] * x[c][1] + x[c][2] * x[c][2]);
            q[c][1] = xt[s ? nt : 0];
            q[c][2] = phi_of(x[c][0], x[c][1]);
            val[c]  = r_ok(q[c][0]) && phi_ok(q[c][2]);
        }
        for (int s = 0; s < 2; ++s) { // phi: the half-planes of the edges
            const int c = 4 + s;
            if (!val[c]) continue;
            const double sn = f.edges(4 + s), cs = f.edges(6 + s);
            const double dum1 = p[0] * sn - p[1] * cs;
            const double dum2 = u[1] * cs - u[0] * sn;
            ds[c]             = dum2 == 0 ? -1e99 : dum1 / dum2;
            if (ds[c] <= 0) val[c] = false;
            at(ds[c], x[c]);
            q[c][0] = std::sqrt(
                x[c][0] * x[c][0] + x[c][1] * x[c][1] + x[c][2] * x[c][2]);
            q[c][1]           = std::acos(x[c][2] / q[c][0]);
            q[c][2]           = phi_of(x[c][0], x[c][1]);
            const double edge = xp[s ? np : 0];
            if (std::fabs(q[c][2] - edge) < 1e-4 ||
                std::fabs(s ? q[c][2] + twopi - edge : q[c][2] - twopi - edge) <
                    1e-4)
                q[c][2] = edge;
            else val[c] = false;
            val[c] = val[c] && r_ok(q[c][0]) && theta_ok(q[c][1]);
        }
        int    face  = 0;
        double cross = 1e99;
        for (int c = 0; c < 6; ++c)
            if (val[c] && (c == 0 || ds[c] < cross))
                face = c + 1, cross = ds[c];
        double ds0 = 1e99; // a star first, before the grid and dsend
        int    sph = sp.outside(p, u, ds0, mirror);
        if (ds0 > (cross < dsend ? cross : dsend)) sph = 0, ds0 = 1e99;
        else face = 0;
        if (face == 0) { // misses the grid, or hits a star
            if (sph == 0) return {0, 0, 0};
            at(ds0, p);
            reflect(nullptr);
            return {ds0, 0, 0, sph};
        }
        if (cross > dsend) { // Fortran keeps icross = the face it would hit
            at(dsend, p);
            reflect(nullptr);
            return {dsend, face, 0};
        }
        const int c = face - 1, d = c / 2;
        for (int e = 0; e < 3; ++e) p[e] = x[c][e];
        if (face != 3) reflect(&q[c][1]); // not for theta1 (as in Fortran)
        if (face == 1) { // back onto r_in (only there, as in Fortran)
            const double s =
                q[0][0] / std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
            for (int e = 0; e < 3; ++e) p[e] = p[e] * s;
        }
        int i[3];
        for (int e = 0; e < 3; ++e)
            i[e] = e == d ? (c % 2 ? g.n[e] - 1 : 0) : cell_of(e, q[c][e]);
        const int k = i[0] + nr * (i[1] + nt * i[2]);
        r.cell      = m.cell(m.enter(k, d, c % 2, q[c]));
        return {cross, -face, 0};
    }
    // Inside a cell: the nearest of its faces, or dsend
    const int k = m.node(r.cell);
    double    lo[3], hi[3];
    m.bounds(k, lo, hi);
    int    face  = 0; // 1, 2: inner, outer sphere; 3, 4: theta (pole side,
                      // equator side above the equator); 5, 6: phi lo, hi
    double cross = dsend;
    if (x0dotdir < 0) {
        const double det = x0dotdir * x0dotdir + lo[0] * lo[0] - r02;
        if (det > 0) {
            double t = -x0dotdir - std::sqrt(det);
            if (t < 0) t = 0; // round-off
            if (t < cross) face = 1, cross = t;
        }
    }
    {
        const double det = x0dotdir * x0dotdir + hi[0] * hi[0] - r02;
        double       t   = -x0dotdir + std::sqrt(det);
        if (t < 0) t = 0;
        if (t < cross) face = 2, cross = t;
    }
    bool top = true, crossequator = false;
    if (ydim) {
        top = lo[1] < pihalf;
        int          lev;
        const int    it = m.fine(k, 1, lev);
        const double c2 = f.costsq2(it, lev);
        if (c2 == 0 && u[2] != 0) { // the equator
            const double t = -p[2] / u[2];
            if (t > 0 && t < cross)
                face = p[2] < 0 ? 3 : 4, cross = t, crossequator = true;
        }
        for (int s = 0; s < 2; ++s) { // cone 1 (pole side), cone 2
            const double st2 = s ? f.sintsq2(it, lev) : f.sintsq1(it, lev);
            const double ct2 = s ? c2 : f.costsq1(it, lev);
            if (s ? ct2 == 0 : !(st2 > 0)) continue;
            const double pa =
                ct2 * (u[0] * u[0] + u[1] * u[1]) - st2 * (u[2] * u[2]);
            const double pb = 2.0 * ct2 * (u[0] * p[0] + u[1] * p[1]) -
                              2.0 * st2 * u[2] * p[2];
            const double pc =
                ct2 * (p[0] * p[0] + p[1] * p[1]) - st2 * (p[2] * p[2]);
            const double eps = 4.0 * pa * pc / (pb * pb + 1e-99);
            const double det = pb * pb - 4.0 * pa * pc;
            if (!(det > 0)) continue;
            const double e2 = eps * eps;
            const double sr =
                1.0 + 0.25 * eps + 0.125 * e2 + 0.078125 * (e2 * eps);
            double t = -1;
            if (std::fabs(eps) < 1e-4 && (s ? pb > 0 : pb < 0))
                t = s ? -(pc / pb) * sr : (pc / std::fabs(pb)) * sr;
            else if (pa != 0)
                t = s ? -0.5 * (pb - std::sqrt(det)) / pa
                      : -0.5 * (pb + std::sqrt(det)) / pa;
            else continue;
            if (t > 0 && t < cross) face = (top == (s == 0)) ? 3 : 4, cross = t;
        }
    }
    if (zdim) {
        int       lev;
        const int ip = m.fine(k, 2, lev);
        for (int s = 0; s < 2; ++s) { // only outgoing: dum2 < 0 or > 0
            const double sn   = s ? f.sinp2(ip, lev) : f.sinp1(ip, lev);
            const double cs   = s ? f.cosp2(ip, lev) : f.cosp1(ip, lev);
            const double dum1 = p[0] * sn - p[1] * cs;
            const double dum2 = u[1] * cs - u[0] * sn;
            const double t =
                (s ? dum2 > small : dum2 < -small) ? dum1 / dum2 : -1.0;
            if (t >= 0 && t < cross) face = 5 + s, cross = t;
        }
    }
    bool maxphi = false;
    if (maxdeltasina > 0) {
        double a[3] = {p[1] * u[2] - p[2] * u[1],
            p[2] * u[0] - p[0] * u[2],
            p[0] * u[1] - p[1] * u[0]};
        for (int e = 0; e < 3; ++e) a[e] = a[e] * cross / (r0 * (r0 + cross));
        const double sa = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        if (sa > maxdeltasina)
            cross = cross * maxdeltasina / sa, face = 0, maxphi = true;
    }
    const int sph = sp.in_cell(r.cell, p, u, cross); // a star first
    if (sph) face = 0;
    at(cross, p);
    if (ydim) {
        if (top ? p[2] < 0 : p[2] > 0) p[2] = 0;
        if (crossequator && face == (top ? 4 : 3)) {
            p[2] = 0;
            if (mirror) u[2] = std::fabs(u[2]);
        }
    }
    if (face == 0) return {cross, 0, 0, sph, maxphi}; // stops inside the cell
    const int  d  = (face - 1) / 2;
    const bool up = face % 2 == 0;
    // reflected at the mirror: back into the same cell
    const int  next =
        crossequator && mirror && face == 4 ? k : m.neighbour(k, d, up);
    if (next < 0) { // leaves the grid: a little further, off the face
        if (d == 0) {
            const double s = up ? 1.0 + shift : 1.0 - shift;
            for (int e = 0; e < 3; ++e) p[e] = p[e] * s;
        } else if (d == 1) {
            const double rcyl = std::sqrt(p[0] * p[0] + p[1] * p[1]);
            const double dum  = shift * p[2] / rcyl;
            p[0]              = up ? p[0] + p[0] * dum : p[0] - p[0] * dum;
            p[1]              = up ? p[1] + p[1] * dum : p[1] - p[1] * dum;
            p[2]              = up ? p[2] - shift * rcyl : p[2] + shift * rcyl;
        } else {
            p[0] = up ? p[0] - shift * p[1] : p[0] + shift * p[1];
            p[1] = up ? p[1] + shift * p[0] : p[1] - shift * p[0];
        }
        r.cell = -1;
        return {cross, face, 0};
    }
    double q[3];
    rthphi(p, q); // a copy: find_subcell's tie moves do not move the ray
    const int leaf = m.enter(next, d, !up, q);
    r.cell         = m.cell(leaf);
    return {cross, leaf == next ? face : -(2 * d + 2 - up), 0};
}

RADMC_HD RayStep next_crossing_spher(const RegularGrid &g,
    const SpherFaces                                   &f,
    RayState                                           &r,
    double                                              dsend,
    const Spheres                                      &sp           = {},
    double                                              maxdeltasina = 0) {
    return next_crossing_spher(RegularNodes{g},
        g,
        f,
        r,
        dsend,
        sp,
        maxdeltasina);
}

RADMC_HD RayStep next_crossing_spher(const Octree &t,
    const SpherFaces                              &f,
    RayState                                      &r,
    double                                         dsend,
    const Spheres                                 &sp           = {},
    double                                         maxdeltasina = 0) {
    return next_crossing_spher(TreeNodes{t},
        t.base,
        f,
        r,
        dsend,
        sp,
        maxdeltasina);
}

} // namespace radmc
