// Photon launch from the stars, as in walk_full_path_bjorkmanwood and
// walk_full_path_scat (montecarlo_module): same arithmetic, same order of
// random numbers.
#pragma once

#include <cmath>
#include <radmc/sample.hpp>

namespace radmc {

// The stars as montecarlo_compute_total_luminosities leaves them
struct Stars {
    TableView<double> pos, r, fraclum, lumcum, spec_cum, contsph;
    TableView<int>    cell; // star_cellindex: 1-based, 0 outside the grid
    bool              sphere = false; // star_sphere
    RADMC_HD int      n() const { return int(r.n0); }
};

struct Launch {
    double x[3], d[3];
    int    cell, star; // 0-based, cell -1 outside the grid
};

// Which star (by luminosity), where and in which direction. weighted:
// mc_weighted_photons (no spheres for stars outside the containing
// sphere). false where Fortran stops (STOP 732, star index out of range).
template <class Rng>
RADMC_HD bool emit_star(
    Rng &rng, const Stars &s, bool mirror, bool weighted, Launch &l) {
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
        l.cell        = -1;
        double       rn = rng.uniform();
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

// Frequency (0-based) from star i's spectrum: the thermal Monte Carlo's
// pick after the launch (the monochromatic one has its frequency)
template <class Rng>
RADMC_HD int star_freq(Rng &rng, const Stars &s, int i) {
    return hunt(&s.spec_cum(0, i), int(s.spec_cum.n0), rng.uniform()) - 1;
}

} // namespace radmc
