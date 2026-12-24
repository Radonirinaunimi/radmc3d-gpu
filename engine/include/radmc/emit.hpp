// Photon launch from the stars, as in walk_full_path_bjorkmanwood and
// walk_full_path_scat (montecarlo_module): same arithmetic, same order of
// random numbers.
#pragma once

#include <cmath>
#include <radmc/grid.hpp>
#include <radmc/sample.hpp>

namespace radmc {

// The stars as montecarlo_compute_total_luminosities leaves them; without
// stars, the illumination beams of a 1-D plane-parallel grid (illum_*;
// lumcum, the driver's estar and the frequency pick are then theirs)
struct Stars {
    TableView<double> pos, r, fraclum, lumcum, spec_cum, contsph;
    TableView<int>    cell; // star_cellindex: 1-based, 0 outside the grid
    bool              sphere = false; // star_sphere
    TableView<double> ill_cost{}, ill_phi{}, ill_flux{}, ill_spec{};
    RADMC_HD int      n() const { return int(r.n0); }
    RADMC_HD int      nill() const { return n() > 0 ? 0 : int(ill_flux.n0); }
};

// The other sources, as montecarlo_compute_total_luminosities (thermal) or
// _freqdep_luminosities (monochromatic, at its frequency) leaves them;
// tables absent (0 x 0) without the source
struct Sources {
    TableView<double> heatcum;   // heatsource_cum(ncells + 1)
    TableView<double> extcum;    // extlum_intens_cum(nfreq + 1)
    TableView<double> ssrc_cum;  // stellarsrc_lumcum(ncells + 1)
    TableView<double> ssrc_dens; // stellarsrc_dens(ntempl, ncells)
    TableView<double> ssrc_lum;  // stellarsrc_templateslum(ntempl)
    TableView<double> ssrc_spec; // stellarsrc_speccum(nfreq + 1, ntempl)
    TableView<double> bc_cum;    // mc_bc_lumcum(7)
    TableView<double> bc_spec;   // mc_bc_cumspec(nfreq + 1, 2 * 3)
    TableView<double> bc_eps;    // the walls' epsdist (2, 3)
};

// The source of a photon, as walk_full_path_*'s rn against mc_cumlum1..5
// (cumlum[0..4]): 5 stars, 4 thermal boundaries, 3 stellar sources, 2 the
// external field, 1 quantum-heated grains (never: emisquanttot is 0, they
// stop Fortran), 0 the dust's thermal emission
// (monochromatic) or heat sources (thermal)
template <class Rng> RADMC_HD int pick_source(Rng &rng, const double *cumlum) {
    const double rn = cumlum[4] > 0 ? rng.uniform() : 2;
    for (int k = 5; k > 0; --k)
        if (rn >= cumlum[k - 1]) return k;
    return 0;
}

// A stellar source template (0-based) in cell c by the weights w(it), as
// the hunt in stellarsrc_cum
template <class Rng, class W> RADMC_HD int pick_template(Rng &rng, int n, W w) {
    if (n == 1) return 0;
    double dum = 0;
    for (int k = 0; k < n; ++k) dum = dum + w(k);
    const double inv = 1 / dum;
    auto         cum = [&](int i) {
        if (i == n) return 1.0;
        double d = 0;
        for (int k = 0; k < i; ++k) d = d + w(k);
        return d * inv;
    };
    return hunt_by(n + 1, cum, rng.uniform()) - 1;
}

// From the grid's containing sphere (x, y, z, r) inwards, Lambertian
template <class Rng>
RADMC_HD void emit_extlum(Rng &rng,
    const TableView<double>   &cs,
    bool                       mirror,
    double                     x[3],
    double                     d[3]) {
    const double twopi = 6.28318530717958647692528676656;
    double       p[3];
    random_dir(rng, p);
    for (int e = 0; e < 3; ++e) x[e] = cs(e) + p[e] * cs(3);
    if (mirror && x[2] < 0) x[2] = -x[2];
    double rn       = rng.uniform();
    d[0]            = std::sqrt(rn);
    const double ph = twopi * rng.uniform();
    rn              = std::sqrt(1 - rn);
    d[1] = rn * std::cos(ph), d[2] = rn * std::sin(ph);
    for (int e = 0; e < 3; ++e) p[e] = -p[e];
    rotate_vec(d, p);
}

// From a thermal boundary of the Cartesian grid xi (n cells per
// dimension, igrid_coord coord): position x, direction d, the wall (idir
// 0-2, ilr 0 lower, 1 upper); false where Fortran stops. (Fortran's stop
// on plane-parallel x, y walls is unreachable: they have no luminosity.)
template <class Rng>
RADMC_HD bool emit_bc(Rng &rng,
    const Sources         &s,
    const double *const   *xi,
    const int             *n,
    int                    coord,
    double                 x[3],
    double                 d[3],
    int                   &idir,
    int                   &ilr) {
    const double twopi = 6.28318530717958647692528676656;
    const int    ib    = hunt(&s.bc_cum(0), 7, rng.uniform() * s.bc_cum(6));
    if (ib < 1 || ib > 6) return false; // stop 72
    idir = (ib - 1) / 2, ilr = (ib - 1) % 2;
    double       rn   = rng.uniform();
    const double perp = std::sqrt(rn), ph = twopi * rng.uniform();
    rn                 = std::sqrt(1 - rn);
    const double pl[2] = {rn * std::cos(ph), rn * std::sin(ph)};
    for (int e = 0, j = 0; e < 3; ++e)
        if (e != idir) d[e] = pl[j++];
    const double eps = s.bc_eps(ilr, idir);
    x[idir]          = ilr == 0 ? xi[idir][0] + eps : xi[idir][n[idir]] - eps;
    d[idir]          = ilr == 0 ? perp : -perp;
    for (int e = 0; e < 3; ++e) // plane-parallel x (and for 1-D y) is 0
        if (e != idir) {
            const double rn = rng.uniform();
            x[e] = e < (coord == 10 ? 2 : coord == 20)
                       ? 0
                       : xi[e][0] + rn * (xi[e][n[e] - 1] - xi[e][0]);
        }
    return true;
}

struct Launch {
    double x[3], d[3];
    int    cell, star; // 0-based, cell -1 outside the grid
};

// Which star (by luminosity), where and in which direction. weighted:
// mc_weighted_photons (no spheres for stars outside the containing
// sphere). false where Fortran stops (STOP 732, star index out of range).
template <class Rng>
RADMC_HD bool
emit_star(Rng &rng, const Stars &s, bool mirror, bool weighted, Launch &l) {
    const double twopi = 6.28318530717958647692528676656;
    int          i     = 0;
    if (s.n() > 1) {
        i = hunt(s.lumcum.a, s.n() + 1, rng.uniform()) - 1;
        if (i < 0 || i >= s.n()) return false;
    }
    l.star = i;
    if (s.sphere && !(weighted && s.fraclum(i) != 1)) {
        // A random point on the sphere, Lambertian direction out of it
        double p[3];
        random_dir(rng, p);
        for (int e = 0; e < 3; ++e)
            l.x[e] = s.pos(e, i) + p[e] * s.r(i) * 1.000000000001;
        if (mirror && l.x[2] < 0) l.x[2] = -l.x[2];
        l.cell          = -1;
        double rn       = rng.uniform();
        l.d[0]          = std::sqrt(rn);
        const double ph = twopi * rng.uniform();
        rn              = std::sqrt(1 - rn);
        l.d[1] = rn * std::cos(ph), l.d[2] = rn * std::sin(ph);
        rotate_vec(l.d, p);
        return true;
    }
    for (int e = 0; e < 3; ++e) l.x[e] = s.pos(e, i);
    if (mirror && l.x[2] != 0) return false; // STOP 732
    if (s.fraclum(i) == 1) random_dir(rng, l.d);
    else {
        // Into the cone towards the grid's containing sphere
        const double dum = s.fraclum(i) * rng.uniform();
        l.d[0]           = 1 - 2 * dum;
        const double st  = 2 * std::sqrt(dum - dum * dum);
        const double ph  = twopi * rng.uniform();
        l.d[1] = st * std::cos(ph), l.d[2] = st * std::sin(ph);
        double p[3];
        for (int e = 0; e < 3; ++e) p[e] = s.contsph(e) - s.pos(e, i);
        const double f = 1 / std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        for (int e = 0; e < 3; ++e) p[e] = p[e] * f;
        rotate_vec(l.d, p);
    }
    if (mirror) l.d[2] = std::fabs(l.d[2]);
    l.cell = s.cell(i) - 1;
    return true;
}

// An illumination beam (by lumcum) of the 1-D plane-parallel grid g: from
// x = y = 0, a grid height above (or below) the slab, along -(its
// direction to the source); false where Fortran stops
template <class Rng>
RADMC_HD bool
emit_illum(Rng &rng, const Stars &s, const RegularGrid &g, Launch &l) {
    int i = 0;
    if (s.nill() > 1) {
        i = hunt(s.lumcum.a, s.nill() + 1, rng.uniform()) - 1;
        if (i < 0 || i >= s.nill()) return false;
    }
    const double z0 = g.xi[2][0], z1 = g.xi[2][g.n[2]], c = s.ill_cost(i);
    l.star = i, l.cell = -1;
    l.x[0] = l.x[1] = 0;
    l.x[2]          = c > 0 ? z1 + std::fabs(z1 - z0) : z0 - std::fabs(z1 - z0);
    l.d[2]          = -c;
    const double dum = std::sqrt(1 - c * c);
    l.d[1]           = dum * std::cos(s.ill_phi(i)),
    l.d[0]           = dum * std::sin(s.ill_phi(i));
    return true;
}

// Frequency (0-based) from star (or beam) i's spectrum: the thermal Monte
// Carlo's pick after the launch (the monochromatic one has its frequency)
template <class Rng> RADMC_HD int star_freq(Rng &rng, const Stars &s, int i) {
    const TableView<double> &c = s.n() > 0 ? s.spec_cum : s.ill_spec;
    return hunt(&c(0, i), int(c.n0), rng.uniform()) - 1;
}

} // namespace radmc
