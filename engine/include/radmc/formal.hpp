// The camera's formal solution, first order: camera_serial_raytrace (camera
// module) with camera_secondorder off and camera_tracemode 1, and the dust
// part of sources_get_src_alp (sources module), with the same arithmetic.
// Cartesian grids, regular or oct-tree. Not yet: stars as spheres, thermal
// boundaries, spherical grids, gas continuum, lines, stellar sources,
// userdef_srcalp, aligned grains, the 2-D scattering mode, Stokes vectors.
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
    RADMC_HD int      nspec() const { return rho.ncomp; }
};

// sources_get_src_alp at frequency inu in cell c (>= 0): the extinction
// alp and the source function src
RADMC_HD void
src_alp(const Formal &f, int c, int inu, double &src, double &alp) {
    double a = 0, j = 0;
    for (int k = 0; k < f.nspec(); ++k)
        a = a + f.rho(c, k) * f.kappa_a(inu, k) +
            f.rho(c, k) * f.kappa_s(inu, k);
    for (int k = 0; k < f.nspec(); ++k)
        j = j + f.rho(c, k) * f.kappa_a(inu, k) *
                    bplanck(f.temp(c, k), f.freq[inu]);
    if (f.scatsrc.a) j = j + f.scatsrc(f.scatsrc.n0 == 1 ? 0 : inu, c);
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

// The ray from pos along the unit vector dir towards an observer at
// distance (1e99: at infinity): adds the emission of every cell it
// crosses to intensity[inu0..inu1] (which holds what enters the ray), at
// Fortran's positions and path lengths. Returns celldxmin, the size of
// the smallest cell crossed; stuck (if given) is set if a corner took more
// than max_corner_nudges moves, where Fortran loops forever. With step > 1
// only every step-th frequency from inu0 (one lane of a warp-per-ray).
RADMC_HD double formal_trace(const Formal &f,
    const double                           pos[3],
    const double                           dir[3],
    double                                 distance,
    int                                    inu0,
    int                                    inu1,
    double                                *intensity,
    bool                                  *stuck = nullptr,
    int                                    step  = 1) {
    RayState r{
        {pos[0], pos[1], pos[2]},
        {dir[0], dir[1], dir[2]},
        f.has_tree ? f.tree.locate(pos[0], pos[1], pos[2])
                   : f.grid.locate(pos[0], pos[1], pos[2])
    };
    double dsend   = distance;
    int    deepest = 0;
    for (bool arrived = false; !arrived;) {
        const double  p[3] = {r.pos[0], r.pos[1], r.pos[2]};
        const int     c    = r.cell;
        const RayStep s    = f.has_tree ? next_crossing_cart(f.tree, r, dsend)
                                        : next_crossing_cart(f.grid, r, dsend);
        if (stuck && s.nudges > max_corner_nudges) *stuck = true;
        arrived = r.cell < 0;
        if (f.has_tree && !arrived) {
            const int lev = f.tree.level[f.tree.node[r.cell]];
            if (lev > deepest) deepest = lev; // std::max is host-only
        }
        // the path length from the positions, as Fortran takes it
        const double ds = std::sqrt((r.pos[0] - p[0]) * (r.pos[0] - p[0]) +
                                    (r.pos[1] - p[1]) * (r.pos[1] - p[1]) +
                                    (r.pos[2] - p[2]) * (r.pos[2] - p[2]));
        if (c >= 0) // outside, Fortran's src = alp = 0 leave it as it is
            for (int inu = inu0; inu <= inu1; inu += step)
                formal_step(f, c, inu, ds, intensity[inu]);
        dsend = dsend - ds;
        // Stopped inside a cell (an observer inside the grid): Fortran's
        // stepper keeps the cell, and its loop goes on with ds = 0 forever
        if (dsend <= 0) break;
    }
    return (f.grid.xi[0][1] - f.grid.xi[0][0]) / double(1 << deepest);
}

} // namespace radmc
