// The camera's formal solution, first order: camera_serial_raytrace (camera
// module) with camera_secondorder off, in each camera_tracemode, and the
// dust and gas continuum (free-free, gascont_addto_jnu_alpnu) parts of
// sources_get_src_alp (sources module), with the same arithmetic.
// Cartesian and spherical grids, regular or oct-tree. Not yet: stars as
// spheres, thermal boundaries, lines, aligned grains, the 2-D scattering
// mode, Stokes vectors. What only Fortran can compute per cell (stellar
// sources, userdef_srcalp) it computes, and the engine reads.
#pragma once

#include <cmath>
#include <radmc/field.hpp>
#include <radmc/octree.hpp>
#include <radmc/raytrace.hpp>
#include <radmc/table.hpp>

namespace radmc {

// bplanck of rtglobal_module
RADMC_HD double bplanck(double temp, double nu) {
    if (temp == 0) return 0;
    const double xx = 4.7989e-11 * nu / temp;
    if (xx > 709.78271) return 0;
    return 1.47455e-47 * nu * nu * nu / (std::exp(xx) - 1) + 1e-290;
}

struct Formal {
    RegularGrid       grid;
    Octree            tree{}; // if has_tree (tree.base == grid)
    bool              has_tree = false;
    const double     *freq;      // the camera's frequencies
    CellView<double>  rho, temp; // dustdens, dusttemp (nspec, ncells)
    // sources_dustkappa_a, _s (nfreq, nspec) at those frequencies (kappa_s
    // 0 without scattering)
    TableView<double> kappa_a, kappa_s;
    // Scattering source mcscat_scatsrc_iquv(:, :, 1, dir) of this view, as
    // (n0, ncells): n0 = 1 (camera_mcscat_monochromatic) for any frequency;
    // absent: no scattering (scattering_mode 0)
    TableView<double> scatsrc{};
    SpherFaces        faces{}; // spherical grids
    // spherical grids' cell size estimate: camera_min_drr, _max_dangle,
    // _min_dangle, _spher_cavity_relres
    double            min_drr = 0.003, max_dangle = 0.3, min_dangle = 0.05;
    double            cavity_relres = 0.05;
    // camera_tracemode: 1 the intensity, -1 the dust column (tracecolumn),
    // -2 the optical depth (tracetau), -3 the tau surface (tausurf)
    int               mode          = 1;
    // without dust (rt_incl_dust off): rho and temp empty (ncomp 0), no
    // scattering source
    // free-free (rt_incl_gascont and _freefree): gastemp, electron_numdens,
    // ion_numdens
    bool              ff            = false;
    CellView<double>  tgas{}, ne{}, ni{};
    // if given, sources_get_src_alp's src and alp per cell (ncomp: the
    // frequencies from cinu0), computed by Fortran, in place of the above
    CellView<double>  csrc{}, calp{};
    int               cinu0 = 0;
    RADMC_HD int      nspec() const { return rho.ncomp; }
};

// sources_get_src_alp at frequency inu in cell c (>= 0): the extinction
// alp and the source function src
RADMC_HD void
src_alp(const Formal &f, int c, int inu, double &src, double &alp) {
    if (f.calp.data) {
        src = f.csrc(c, inu - f.cinu0), alp = f.calp(c, inu - f.cinu0);
        return;
    }
    double a = 0, j = 0;
    for (int k = 0; k < f.nspec(); ++k)
        a = a + f.rho(c, k) * f.kappa_a(inu, k) +
            f.rho(c, k) * f.kappa_s(inu, k);
    for (int k = 0; k < f.nspec(); ++k)
        j = j + f.rho(c, k) * f.kappa_a(inu, k) *
                    bplanck(f.temp(c, k), f.freq[inu]);
    if (f.scatsrc.a) j = j + f.scatsrc(f.scatsrc.n0 == 1 ? 0 : inu, c);
    if (f.ff) { // Gordon & Sorochenko (2002) Eq. 2.96, as Fortran writes it
        const double t = f.tgas(c), nu = f.freq[inu];
        const double al = 0.2120 * f.ne(c) * f.ni(c) * std::pow(nu, -2.1) *
                          std::pow(t, -1.35);
        a               = a + al;
        j               = j + al * bplanck(t, nu);
    }
    src = j / (a + 1e-199);
    alp = a;
}

// One first-order step over ds at frequency inu in cell c
RADMC_HD void
formal_step(const Formal &f, int c, int inu, double ds, double &intensity) {
    double src, alp;
    src_alp(f, c, inu, src, alp);
    double xp = alp * ds, xp1;
    if (xp > 1e-4) {
        xp  = std::exp(-xp);
        xp1 = 1 - xp;
    } else {
        xp1 = xp;
        xp  = std::exp(-xp);
    }
    intensity = xp * intensity + xp1 * src;
}

// camera_serial_raytrace's cell size in spherical grids after a step to
// r.cell: its extent in r, theta and (from theta, so in Fortran) phi,
// within limits, projected on the ray; a ray outside that passed within
// the inner radius takes a fraction of it
RADMC_HD double spher_celldx(const Formal &f, const RayState &r, double dx) {
    const double  pi = 3.14159265358979323846264338328;
    const double *p = r.pos, *u = r.dir;
    if (r.cell >= 0) {
        double lo[3], hi[3];
        if (f.has_tree) f.tree.bounds(f.tree.node[r.cell], lo, hi);
        else {
            const int *n    = f.grid.n;
            const int  i[3] = {r.cell % n[0],
                r.cell / n[0] % n[1],
                r.cell / (n[0] * n[1])};
            for (int d = 0; d < 3; ++d)
                lo[d] = f.grid.xi[d][i[d]], hi[d] = f.grid.xi[d][i[d] + 1];
        }
        const double rc = 0.5 * (lo[0] + hi[0]), tc = 0.5 * (lo[1] + hi[1]);
        const double dr = std::fmax(hi[0] - lo[0], rc * f.min_drr);
        const double dt = rc * std::fmax(std::fmin(hi[1] - lo[1], f.max_dangle),
                                   f.min_dangle);
        const double m  = tc < 1 ? tc : (pi - tc < 1 ? pi - tc : 1);
        const double dp = rc * std::fmax(std::fmin(m * std::fabs(hi[1] - lo[1]),
                                             f.max_dangle),
                                   f.min_dangle);
        const double rr = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        const double proj =
            std::fabs(u[0] * p[0] + u[1] * p[1] + u[2] * p[2]) / rr;
        const double a = std::fabs(u[2]);
        return std::fmin(dx,
            std::fmax(dr,
                std::fmin(std::fmin(dt, dp), (a * dt + (1 - a) * dp) * proj)));
    }
    const double d = u[0] * p[0] + u[1] * p[1] + u[2] * p[2];
    const double x = p[0] - d * u[0], y = p[1] - d * u[1], z = p[2] - d * u[2];
    if (std::sqrt(x * x + y * y + z * z) <= f.grid.xi[0][0])
        return std::fmin(dx, f.cavity_relres * f.grid.xi[0][0]);
    return dx;
}

constexpr double bad_taustop = -2e91; // tau - tausurface is never that

// Mode -3 over ds from p to q in cell c: the optical depth tau (in
// intensity) reaches taustop, then xyz becomes the point where it does,
// by linear interpolation, and taustop 1e91; -1e91 if taustop <= 0.
// Where the interpolation falls outside the step (Fortran: STOP 9223)
// taustop becomes bad_taustop.
RADMC_HD void    tau_step(const Formal &f,
    int                              c,
    int                              inu,
    double                           ds,
    const double                     p[3],
    const double                     q[3],
    double                          &tau,
    double                          &taustop,
    double                          *xyz) {
    double src, alp;
    src_alp(f, c, inu, src, alp);
    const double dtau = alp * ds, next = tau + dtau;
    if (next >= taustop) {
        if (taustop <= 0) xyz[0] = xyz[1] = xyz[2] = -1e91;
        else {
            const double eps = (taustop - tau) / dtau;
            for (int d = 0; d < 3; ++d) xyz[d] = p[d] + eps * (q[d] - p[d]);
            taustop = eps > 1 || eps < 0 ? bad_taustop : 1e91;
        }
    }
    tau = next;
}

// The ray from pos along the unit vector dir towards an observer at
// distance (1e99: at infinity): adds what f.mode integrates in every cell
// it crosses to intensity[inu0..inu1] (which holds what enters the ray),
// at Fortran's positions and path lengths: the emission, the dust column
// (at inu0 only, as Fortran; so step 1), the optical depth, or in mode -3
// the tau surface with taustop and xyz (3 per frequency), see tau_step
// (without them, the optical depth). Returns
// celldxmin, the size of the smallest cell crossed (in spherical grids
// Fortran's estimate from the cells' extent across the ray); stuck (if given)
// is set if a corner took more than max_corner_nudges moves, where Fortran
// loops forever. With step > 1 only every step-th frequency from inu0 (one lane
// of a warp-per-ray).
RADMC_HD double formal_trace(const Formal &f,
    const double                           pos[3],
    const double                           dir[3],
    double                                 distance,
    int                                    inu0,
    int                                    inu1,
    double                                *intensity,
    bool                                  *stuck   = nullptr,
    int                                    step    = 1,
    double                                *taustop = nullptr,
    double                                *xyz     = nullptr) {
    const bool spher = f.grid.coord >= 100;
    RayState   r{
        {pos[0], pos[1], pos[2]},
        {dir[0], dir[1], dir[2]},
        0
    };
    if (spher && f.faces.edges(11) != 0) { // the mirror at the equator
        if (r.pos[2] == 0) r.dir[2] = std::fabs(r.dir[2]);
        else if (r.pos[2] < 0) r.pos[2] = -r.pos[2], r.dir[2] = -r.dir[2];
    }
    r.cell       = f.has_tree ? f.tree.locate(r.pos[0], r.pos[1], r.pos[2])
                              : f.grid.locate(r.pos[0], r.pos[1], r.pos[2]);
    double dsend = distance, celldxmin = 1e99;
    int    deepest = 0;
    for (bool arrived = false; !arrived;) {
        const double  p[3] = {r.pos[0], r.pos[1], r.pos[2]};
        const int     c    = r.cell;
        const RayStep s =
            spher
                ? (f.has_tree ? next_crossing_spher(f.tree, f.faces, r, dsend)
                              : next_crossing_spher(f.grid, f.faces, r, dsend))
                : (f.has_tree ? next_crossing_cart(f.tree, r, dsend)
                              : next_crossing_cart(f.grid, r, dsend));
        if (stuck && s.nudges > max_corner_nudges) *stuck = true;
        // spherical: arrived once a ray outside does not (re-)enter (it may
        // cross the inner cavity); or it stops inside a cell (at distance:
        // a local observer in the grid)
        arrived = (c >= 0 && s.icross == 0 && s.sphere == 0) ||
                  (spher ? c < 0 && r.cell < 0 && s.sphere == 0 : r.cell < 0);
        if (spher) celldxmin = spher_celldx(f, r, celldxmin);
        else if (f.has_tree && !arrived) {
            const int lev = f.tree.level[f.tree.node[r.cell]];
            if (lev > deepest) deepest = lev; // std::max is host-only
        }
        // the path length from the positions, as Fortran takes it
        const double ds = std::sqrt((r.pos[0] - p[0]) * (r.pos[0] - p[0]) +
                                    (r.pos[1] - p[1]) * (r.pos[1] - p[1]) +
                                    (r.pos[2] - p[2]) * (r.pos[2] - p[2]));
        // outside, Fortran's src = alp = dustdens = 0 leave it as it is
        if (c >= 0 && f.mode == -1)
            for (int k = 0; k < f.nspec(); ++k)
                intensity[inu0] = intensity[inu0] + f.rho(c, k) * ds;
        else if (c >= 0)
            for (int inu = inu0; inu <= inu1; inu += step) {
                if (f.mode == 1) formal_step(f, c, inu, ds, intensity[inu]);
                else if (f.mode == -3 && taustop && xyz)
                    tau_step(f,
                        c,
                        inu,
                        ds,
                        p,
                        r.pos,
                        intensity[inu],
                        taustop[inu],
                        xyz + 3 * inu);
                else {
                    double src, alp;
                    src_alp(f, c, inu, src, alp);
                    intensity[inu] = intensity[inu] + alp * ds;
                }
            }
        dsend = dsend - ds;
    }
    if (spher) return celldxmin;
    return (f.grid.xi[0][1] - f.grid.xi[0][0]) / double(1 << deepest);
}

} // namespace radmc
