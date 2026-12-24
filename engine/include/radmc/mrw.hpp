// The modified random walk of Min et al. (2009) in optically thick cells
// (mod_random_walk): modified_random_walk, mrw_step, the *_lite cell
// geometry, mrw_check_if_in_cell, mrw_calculate_rossmean and
// mrw_get_planckopac_dbase of montecarlo_module, with the same arithmetic
// and order of random numbers. The walk in the cell is in thermal.hpp.
#pragma once

#include <cmath>
#include <radmc/mono.hpp>

namespace radmc {

struct Mrw {
    bool   on      = false; // mod_random_walk
    int    trigger = 0;     // mrw_count_trigger
    double enthres = 0, tauthres = 0, gamma = 0, stepback = 0, tempthres = 0;
    TableView<double> temp, kplanck;   // mrw_db_temp, _kappa_abs_planck
    TableView<double> freq;            // freq_nu, freq_dnu (nfreq, 2)
    double           *state = nullptr; // (3, ncells): mrw_cumulener_bk,
                                       // mrw_alpha_tot_ross, _cell_uses_mrw
};

// bplanckdt of rtglobal_module
RADMC_HD double bplanckdt(double temp, double nu) {
    const double xx = 4.7989e-11 * nu / temp;
    if (xx > 709.78271) return 0;
    const double e = std::exp(xx), nu4 = (nu * nu) * (nu * nu),
                 t2 = temp * temp;
    if (e < 1e33)
        return 7.07661334104e-58 * nu4 * e / ((e - 1) * (e - 1) * t2) + 1e-290;
    const double yy = e * t2;
    if (yy > 1.7976879e308) return 0;
    return 7.07661334104e-58 * nu4 / yy + 1e-290;
}

// mrw_calculate_rossmean: the Rosseland mean extinction of cell c at temp
RADMC_HD double rossmean(const Mono &m, const Mrw &w, int c, double temp) {
    double d1 = 0, d2 = 0;
    for (std::size_t i = 0; i < w.freq.n0; ++i) {
        double anu = 0;
        for (int k = 0; k < m.nspec(); ++k)
            anu = anu + m.rho(c, k) * (m.kappa_a(i, k) + (1 - m.kappa_g(i, k)) *
                                                             m.kappa_s(i, k));
        const double b = bplanckdt(temp, w.freq(i, 0));
        d1             = d1 + b * w.freq(i, 1);
        d2             = d2 + b * w.freq(i, 1) / (anu + 1e-99);
    }
    return d1 / d2;
}

// mrw_get_planckopac_dbase times the densities of cell c: ap per species,
// their sum tot; false where Fortran stops (also below the table, F-040)
RADMC_HD bool planck_abs(const Mono &m,
    const Mrw                       &w,
    int                              c,
    double                           temp,
    double                          *ap,
    double                          &tot) {
    const int n = int(w.temp.n0), i = hunt(&w.temp(0), n, temp);
    if (i < 1 || i >= n) return false;
    const double eps = (temp - w.temp(i - 1)) / (w.temp(i) - w.temp(i - 1));
    if (eps < 0 || eps > 1) return false;
    const double eps1 = 1 - eps;
    tot               = 0;
    for (int k = 0; k < m.nspec(); ++k) {
        ap[k] =
            (eps1 * w.kplanck(i - 1, k) + eps * w.kplanck(i, k)) * m.rho(c, k);
        tot = tot + ap[k];
    }
    return true;
}

// A cell for the walk: bounds in grid coordinates; spherical grids with
// idim dimensions and sin, cos of the theta (st) and phi (sp) bounds,
// [0 sin, 1 cos][0 lower, 1 upper]
struct MrwCell {
    double x0[3], x1[3];
    bool   spher;
    int    idim;
    double st[2][2], sp[2][2];
};

// find_closest_wall_*_lite: distance to the nearest wall
RADMC_HD double closest_wall(const MrwCell &b, const double p[3]) {
    double d = 1e99;
    auto   f = [&](double v) {
        if (v < d) d = v;
    };
    if (!b.spher) {
        for (int e = 0; e < 3; ++e) f(p[e] - b.x0[e]);
        for (int e = 0; e < 3; ++e) f(b.x1[e] - p[e]);
    } else {
        const double r0 = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        f(r0 - b.x0[0]);
        f(b.x1[0] - r0);
        if (b.idim >= 2) {
            const double rc = std::sqrt(p[0] * p[0] + p[1] * p[1]);
            f(b.st[1][0] * rc - b.st[0][0] * p[2]);
            f(b.st[0][1] * p[2] - b.st[1][1] * rc);
            if (b.idim >= 3 &&
                (b.x0[2] > 1e-10 ||
                    6.28318530717958647692528676656 - b.x1[2] > 1e-10)) {
                f(b.sp[1][0] * p[1] - b.sp[0][0] * p[0]);
                f(b.sp[0][1] * p[0] - b.sp[1][1] * p[1]);
            }
        }
    }
    return d < 0 ? 0 : d;
}

// find_next_location_cart_lite: distance ds to the wall along d, the wall
// (idir 0-2, ilr 0 lower, 1 upper); false where Fortran stops
RADMC_HD bool next_wall_cart(const MrwCell &b,
    const double                            p[3],
    const double                            d[3],
    double                                 &ds,
    int                                    &idir,
    int                                    &ilr) {
    double s[3];
    for (int e = 0; e < 3; ++e) {
        s[e] = d[e] > 0   ? (b.x1[e] - p[e]) / d[e]
               : d[e] < 0 ? (b.x0[e] - p[e]) / d[e]
                          : 1e99;
        if (s[e] < 0) return false;
    }
    const double s12 = s[1] < s[2] ? s[1] : s[2];
    ds               = s[0] < s12 ? s[0] : s12;
    idir             = s[0] <= s12 ? 0 : s[1] <= s[2] ? 1 : 2;
    ilr              = d[idir] > 0 ? 1 : 0;
    return true;
}

// find_next_location_spher_lite: distance ds to the wall along d; false
// where Fortran stops
RADMC_HD bool next_wall_spher(const MrwCell &b,
    const double                             p[3],
    const double                             d[3],
    double                                  &ds) {
    const double r02    = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
    const double rd     = p[0] * d[0] + p[1] * d[1] + p[2] * d[2];
    auto         try_ds = [&](double t) {
        if (t > 0 && t < ds) ds = t;
    };
    ds = 1e99;
    if (rd < 0) {
        const double det = rd * rd + b.x0[0] * b.x0[0] - r02;
        if (det > 0) {
            double t = -rd - std::sqrt(det);
            if (t < 0) t = 0;
            if (t < ds) ds = t;
        }
    }
    {
        const double det = rd * rd + b.x1[0] * b.x1[0] - r02;
        double       t   = -rd + std::sqrt(det);
        if (t < 0) t = 0;
        if (t < ds) ds = t;
    }
    if (b.idim >= 2) {
        const double pihalf = 1.57079632679489661923132169164;
        const bool   top    = b.x0[1] < pihalf;
        if (top ? p[2] < 0 : p[2] > 0) return false;
        const int lo = top ? 0 : 1; // the cone nearer the pole first
        if ((std::fabs(b.x1[1] - pihalf) < 1e-10 ||
                std::fabs(b.x0[1] - pihalf) < 1e-10) &&
            d[2] != 0)
            try_ds(-p[2] / d[2]);
        for (int j = 0; j < 2; ++j) {
            const int    w   = j == 0 ? lo : 1 - lo;
            const double st2 = b.st[0][w] * b.st[0][w],
                         ct2 = b.st[1][w] * b.st[1][w];
            if (j == 0 ? !(st2 > 0) : ct2 == 0) continue;
            const double pa =
                ct2 * (d[0] * d[0] + d[1] * d[1]) - st2 * (d[2] * d[2]);
            const double pb =
                2 * ct2 * (d[0] * p[0] + d[1] * p[1]) - 2 * st2 * d[2] * p[2];
            const double pc =
                ct2 * (p[0] * p[0] + p[1] * p[1]) - st2 * (p[2] * p[2]);
            const double eps = 4 * pa * pc / (pb * pb + 1e-99);
            const double det = pb * pb - 4 * pa * pc;
            if (!(det > 0)) continue;
            const double ser = 1 + 0.25 * eps + 0.125 * (eps * eps) +
                               (5.0 / 64.0) * (eps * eps * eps);
            if (std::fabs(eps) < 1e-4 && (j == 0 ? pb < 0 : pb > 0))
                try_ds(j == 0 ? (pc / std::fabs(pb)) * ser : -(pc / pb) * ser);
            else if (pa != 0)
                try_ds(j == 0 ? -0.5 * (pb + std::sqrt(det)) / pa
                              : -0.5 * (pb - std::sqrt(det)) / pa);
        }
    }
    if (b.idim >= 3) {
        for (int j = 0; j < 2; ++j) {
            const double dum1 = p[0] * b.sp[0][j] - p[1] * b.sp[1][j];
            const double dum2 = d[1] * b.sp[1][j] - d[0] * b.sp[0][j];
            const double t =
                (j == 0 ? dum2 < -1e-12 : dum2 > 1e-12) ? dum1 / dum2 : -1;
            if (t >= 0 && t < ds) ds = t;
        }
    }
    return true;
}

// mrw_check_if_in_cell: 1 inside, 0 not, -1 where Fortran stops
RADMC_HD int in_cell(const MrwCell &b, const double p[3]) {
    double q[3];
    if (b.spher) { // convert_xyz_into_rthetaphi
        const double pi     = 3.14159265358979323846264338328,
                     pihalf = 1.57079632679489661923132169164,
                     twopi  = 6.28318530717958647692528676656;
        q[0] = std::sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        q[1] = std::acos(p[2] / (q[0] + 1e-199));
        if (p[0] == 0) q[2] = p[1] >= 0 ? pihalf : 3 * pihalf;
        else {
            q[2] = std::atan(p[1] / p[0]);
            if (p[0] > 0) {
                if (p[1] < 0) q[2] = q[2] + twopi;
            } else q[2] = q[2] + pi;
        }
        if (q[2] < 0 || q[2] > twopi) return -1;
    } else
        for (int e = 0; e < 3; ++e) q[e] = p[e];
    int in = 1;
    for (int e = 0; e < (b.spher ? b.idim : 3); ++e) {
        const double m  = b.spher ? 1e-8 : 0; // epsmargin
        const double lo = b.spher && e == 0 ? b.x0[0] * (1 - m) : b.x0[e] - m,
                     hi = b.spher && e == 0 ? b.x1[0] * (1 + m) : b.x1[e] + m;
        if (q[e] < lo || q[e] > hi) {
            in                = 0;
            const double size = b.x1[e] - b.x0[e];
            if (q[e] < lo ? b.x0[e] - q[e] > 0.1 * size
                          : q[e] - b.x1[e] > 0.1 * size)
                return -1;
        }
    }
    return in;
}

// A random direction by rejection, as mrw_step and modified_random_walk
template <class Rng> RADMC_HD void mrw_dir(Rng &rng, double d[3]) {
    double dum;
    do {
        for (int e = 0; e < 3; ++e) d[e] = 2 * rng.uniform() - 1;
        dum = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    } while (dum > 1);
    const double s = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    for (int e = 0; e < 3; ++e) d[e] = d[e] / s;
}

// modified_random_walk: the photon walks in cell b, from pos along dir,
// until it leaves (then pos is taumargin back inside) or the cell's
// absorbed energy reaches enthres; false where Fortran stops
template <class Rng>
RADMC_HD bool random_walk(const MrwCell &b,
    const Mrw                           &w,
    Rng                                 &rng,
    double                               pos[3],
    double                               dir[3],
    double                              &energy,
    double                               enerphot,
    double                               enthres,
    double                               aabs,
    double                               aross) {
    const double dum = dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2];
    if (dum == 0 || w.gamma < 2) return false;
    const double sq = std::sqrt(dum);
    for (int e = 0; e < 3; ++e) dir[e] = dir[e] / sq;
    const double lfr    = 1 / aross;
    double       margin = w.stepback * lfr;
    for (;;) {
        double dist = 0;
        if (w.gamma < 1e20) // Fortran's 0.99 is single precision
            dist = closest_wall(b, pos) * double(0.99f);
        if (w.gamma < 1e20 && dist * aross >= w.gamma) { // mrw_step
            const double twicelfr = 2 * lfr;
            if (dist < twicelfr) return false;
            energy = energy + dist * dist / twicelfr * aabs * enerphot;
            double d[3];
            mrw_dir(rng, d);
            for (int e = 0; e < 3; ++e) pos[e] = pos[e] + d[e] * dist;
        } else {
            double dscross;
            int    idir = 0, ilr = 0;
            if (!(b.spher ? next_wall_spher(b, pos, dir, dscross)
                          : next_wall_cart(b, pos, dir, dscross, idir, ilr)))
                return false;
            const double taupath = -std::log(1 - rng.uniform());
            const double dsev    = taupath * lfr,
                         ds      = dscross < dsev ? dscross : dsev;
            for (int e = 0; e < 3; ++e) pos[e] = pos[e] + ds * dir[e];
            energy = energy + ds * aabs * enerphot;
            if (dsev >= dscross) {
                if (!b.spher) pos[idir] = ilr == 0 ? b.x0[idir] : b.x1[idir];
                if (margin > 0) {
                    margin   = margin < dscross ? margin : dscross;
                    double a = 0;
                    for (int e = 0; e < 3; ++e)
                        a = std::fabs(pos[e]) > a ? std::fabs(pos[e]) : a;
                    margin = margin > a * 1e-12 ? margin : a * 1e-12;
                    for (int e = 0; e < 3; ++e)
                        pos[e] = pos[e] - margin * dir[e];
                }
                return true;
            }
            mrw_dir(rng, dir);
        }
        if (energy >= enthres) return true;
    }
}

} // namespace radmc
