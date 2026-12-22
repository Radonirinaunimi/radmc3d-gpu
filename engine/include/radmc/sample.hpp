// Sampling primitives of the Monte Carlo (montecarlo_module), with the
// same arithmetic and the same order of random numbers: any Rng with
// uniform() in (0, 1) (PhotonRng; in the cross-checks Fortran's own ran2
// numbers).
#pragma once

#include <cmath>
#include <radmc/hunt.hpp>
#include <radmc/table.hpp>

namespace radmc {

// montecarlo_randomdir: isotropic, by rejection from the cube
template <class Rng> RADMC_HD void random_dir(Rng &rng, double d[3]) {
    double l2 = 2;
    while (l2 > 1) {
        for (int e = 0; e < 3; ++e) d[e] = 2 * rng.uniform() - 1;
        l2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if (l2 < 1e-4) l2 = 2;
    }
    const double linv = 1 / std::sqrt(l2);
    for (int e = 0; e < 3; ++e) d[e] = d[e] * linv;
}

// montecarlo_rotatevec: v given about (1, 0, 0) turned to be about d
RADMC_HD void rotate_vec(double v[3], const double d[3]) {
    const double l  = std::sqrt(d[0] * d[0] + d[1] * d[1]);
    const double vx = l * v[0] - d[2] * v[2], vy = v[1];
    const double vz = d[2] * v[0] + l * v[2];
    if (l > 1e-10) {
        const double dx = d[0] / l, dy = d[1] / l;
        v[0] = dx * vx - dy * vy, v[1] = dy * vx + dx * vy;
    } else v[0] = vx, v[1] = vy;
    v[2] = vz;
}

// montecarlo_random_pos_in_cell: uniform in the cell's coordinates lo..hi
// (in spherical grids r, theta, phi: not uniform in volume, as Fortran)
template <class Rng>
RADMC_HD void random_pos_in_cell(Rng &rng,
    int                               coord,
    const double                      lo[3],
    const double                      hi[3],
    double                            x[3]) {
    double c[3];
    for (int e = 0; e < 3; ++e) {
        const double rn = rng.uniform();
        c[e]            = lo[e] + (hi[e] - lo[e]) * rn;
    }
    if (coord >= 100) {
        const double st = std::sin(c[1]);
        x[0] = c[0] * st * std::cos(c[2]), x[1] = c[0] * st * std::sin(c[2]);
        x[2] = c[0] * std::cos(c[1]);
        return;
    }
    for (int e = 0; e < 3; ++e) x[e] = c[e];
    if (coord == 10) x[0] = x[1] = 0; // 1-D plane-parallel
    if (coord == 20) x[0] = 0;        // 2-D pencil-parallel
}

// henyeygreenstein_randomdir: about (1, 0, 0)
template <class Rng>
RADMC_HD void hg_random_dir(Rng &rng, double g, double d[3]) {
    if (g != 0) {
        const double g2 = g * g, xi = rng.uniform();
        const double t = (1 - g2) / (1 - g + 2 * g * xi);
        d[0]           = (0.5 / g) * (1 + g2 - t * t);
    } else d[0] = 2 * rng.uniform() - 1;
    double l2 = 2;
    while (l2 > 1) {
        d[1] = 2 * rng.uniform() - 1, d[2] = 2 * rng.uniform() - 1;
        l2 = d[1] * d[1] + d[2] * d[2];
        if (l2 < 1e-4) l2 = 2;
    }
    const double linv = std::sqrt((1 - d[0] * d[0]) / l2);
    d[1] = d[1] * linv, d[2] = d[2] * linv;
}

// henyeygreenstein_phasefunc (normalized to 1 over 4 pi / 4 pi)
RADMC_HD double hg_phasefunc(double g, double mu) {
    const double g2 = g * g;
    return (1 - g2) / std::pow(1 - 2 * g * mu + g2, 1.5);
}

// Tabulated scattering (scattering_mode >= 3), as montecarlo_init leaves
// it: mu grid (1 to -1), Z matrix (munr, nfreq, 6, nspec) and its
// cumulative (munr, nfreq, 2, nspec) as (munr, the rest), kappa_s (nfreq,
// nspec). Frequencies are those of the Monte Carlo.
struct ScatTable {
    TableView<double>      mui, zmatrix, zcumul, kappa_s;
    RADMC_HD const double *z(int inu, int k, int s) const {
        const int nf = kappa_s.n0;
        return &zmatrix(0, inu + nf * (k + 6 * s));
    }
    RADMC_HD const double *zc(int inu, int s) const { // component 1
        return &zcumul(0, inu + kappa_s.n0 * 2 * s);
    }
    // anisoscat_randomdir: about (1, 0, 0); false where Fortran stops
    template <class Rng>
    RADMC_HD bool random_dir(Rng &rng, int inu, int s, double d[3]) const {
        const int     n       = mui.n0;
        const double *c       = zc(inu, s);
        const double  rnumber = rng.uniform() * c[n - 1];
        const int     imu     = hunt(c, n, rnumber); // 1-based
        if (imu < 1 || imu >= n) return false;
        const double eps = (rnumber - c[imu - 1]) / (c[imu] - c[imu - 1]);
        if (eps < 0 || eps > 1) return false;
        const double mu  = (1 - eps) * mui(imu - 1) + eps * mui(imu);
        const double mu1 = std::sqrt(1 - mu * mu);
        const double phi = 6.28318530717958647692528676656 * rng.uniform();
        d[0] = mu, d[1] = mu1 * std::cos(phi), d[2] = mu1 * std::sin(phi);
        return true;
    }
    // anisoscat_phasefunc; -1 where Fortran stops
    RADMC_HD double phasefunc(int inu, int s, double mu) const {
        const int n   = mui.n0;
        int       imu = hunt(&mui(0), n, mu);
        if (imu < 1) imu = 1;
        if (imu >= n) imu = n - 1;
        const double eps = (mu - mui(imu - 1)) / (mui(imu) - mui(imu - 1));
        if (eps < 0 || eps > 1) return -1;
        const double *z = this->z(inu, 0, s);
        const double  p = (1 - eps) * z[imu - 1] + eps * z[imu];
        return p * 12.5663706143591729538505735331 / kappa_s(inu, s);
    }
};

} // namespace radmc
