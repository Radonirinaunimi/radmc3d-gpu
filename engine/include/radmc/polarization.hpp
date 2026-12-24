// Polarized scattering by randomly oriented grains and the thermal
// emission of aligned grains: polarization_module, with the same
// arithmetic and order of random numbers. A photon's Stokes vector is
// (E, Q, U, V) about its direction n and the s vector (perpendicular to
// n) that defines Q; E is kept by the caller.
#pragma once

#include <cmath>
#include <radmc/hunt.hpp>
#include <radmc/sample.hpp>
#include <radmc/table.hpp>

namespace radmc {

struct Stokes {
    double q = 0, u = 0, v = 0, s[3] = {0, 0, 0};
};

// polarization_make_s_vector: some unit vector perpendicular to n; false
// where Fortran stops (STOP 6027)
RADMC_HD bool make_s_vector(const double n[3], double s[3]) {
    if (std::fabs(n[0]) > 0.5) s[0] = -n[2], s[1] = 0, s[2] = n[0];
    else s[0] = 0, s[1] = n[2], s[2] = -n[1];
    const double dum = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    if (dum < 1e-5) return false;
    for (int e = 0; e < 3; ++e) s[e] = s[e] / dum;
    return true;
}

// polarization_rotateunitvector: v turned by ang about the unit vector s
RADMC_HD void rotate_unit_vector(double v[3], const double s[3], double ang) {
    const double cosa = std::cos(ang), sina = std::sin(ang);
    const double inp = v[0] * s[0] + v[1] * s[1] + v[2] * s[2];
    const double y0  = s[0] * inp + (v[0] - inp * s[0]) * cosa +
                       (s[1] * v[2] - s[2] * v[1]) * sina;
    const double y1  = s[1] * inp + (v[1] - inp * s[1]) * cosa +
                       (s[2] * v[0] - s[0] * v[2]) * sina;
    const double y2  = s[2] * inp + (v[2] - inp * s[2]) * cosa +
                       (s[0] * v[1] - s[1] * v[0]) * sina;
    v[0] = y0, v[1] = y1, v[2] = y2;
}

// A unit vector, and s a unit vector perpendicular to n (the checks of
// polarization_module, STOP 41-43 and 51-53)
RADMC_HD bool unit_pair(const double n[3], const double s[3]) {
    const double nn = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
    const double ss = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
    const double ns = n[0] * s[0] + n[1] * s[1] + n[2] * s[2];
    return std::fabs(nn - 1) <= 1e-10 && std::fabs(ss - 1) <= 1e-10 &&
           std::fabs(ns) <= 1e-10;
}

// The tables of polarized scattering: ScatTable's, the theta grid of its
// mu grid (scat_thetai_grid) and polarization_init's phi tables (pol_lin,
// pol_intcos2phi, pol_intsin2phi as (pol_nphi + 1, 3))
struct PolTable {
    ScatTable              t{};
    TableView<double>      thetai{}, phi{};
    RADMC_HD const double *zc(int inu, int k, int s) const { // CZ11, CZ12
        return &t.zcumul(0, inu + t.kappa_s.n0 * (k + 2 * s));
    }
};

// polarization_randomorient_mc_scatter for species s at frequency inu: a
// new direction n and Stokes state st of a photon of energy e; false
// where Fortran stops
template <class Rng>
RADMC_HD bool pol_scatter(const PolTable &p,
    Rng                                  &rng,
    int                                   inu,
    int                                   s,
    double                                e,
    Stokes                               &st,
    double                                n[3]) {
    const int     nmu = p.t.mui.n0, np = p.phi.n0;
    const double *cz11 = p.zc(inu, 0, s), *cz12 = p.zc(inu, 1, s);
    const double *lin = &p.phi(0, 0), *ic = &p.phi(0, 1), *is = &p.phi(0, 2);
    if (!unit_pair(n, st.s)) return false;
    const bool   pol    = !(st.q == 0 && st.u == 0 && st.v == 0);
    const double zint11 = cz11[nmu - 1], zint12 = cz12[nmu - 1];
    if (std::fabs(zint12) > zint11) return false;
    double phi;
    if (pol) {
        const double a1 = zint11, a2 = zint12 * st.q / e,
                     a3      = zint12 * st.u / e;
        const double rnumber = a1 * lin[np - 1] * rng.uniform();
        auto f = [&](int i) { return a1 * lin[i] + a2 * ic[i] + a3 * is[i]; };
        const int j = hunt_by(np, f, rnumber); // 1-based
        if (j < 1 || j >= np) return false;
        const double eps = (rnumber - f(j - 1)) / (f(j) - f(j - 1));
        if (eps < 0 || eps > 1) return false;
        phi = (1 - eps) * lin[j - 1] + eps * lin[j];
    } else phi = rng.uniform() * 6.28318530717958647692528676656;
    rotate_unit_vector(st.s, n, phi);
    if (pol) {
        const double cos2a = std::cos(2 * phi), sin2a = std::sin(2 * phi);
        const double q = st.q * cos2a + st.u * sin2a;
        const double u = -st.q * sin2a + st.u * cos2a;
        st.q = q, st.u = u;
    }
    const double rnumber =
        rng.uniform() * (cz11[nmu - 1] * e + cz12[nmu - 1] * st.q);
    const double a1 = e, a2 = st.q;
    auto         f = [&](int i) { return a1 * cz11[i] + a2 * cz12[i]; };
    const int    j = hunt_by(nmu, f, rnumber);
    if (j < 1 || j >= nmu) return false;
    const double eps = (rnumber - f(j - 1)) / (f(j) - f(j - 1)), eps1 = 1 - eps;
    if (eps < 0 || eps > 1) return false;
    const double theta = eps1 * p.thetai(j - 1) + eps * p.thetai(j);
    double       zz[6];
    for (int k = 0; k < 6; ++k) {
        const double *z = p.t.z(inu, k, s);
        zz[k]           = eps1 * z[j - 1] + eps * z[j];
    }
    const double E = zz[0] * e + zz[1] * st.q, Q = zz[1] * e + zz[2] * st.q;
    const double U = zz[3] * st.u + zz[4] * st.v;
    const double V = -zz[4] * st.u + zz[5] * st.v;
    if (E != 0) st.q = e * Q / E, st.u = e * U / E, st.v = e * V / E;
    else st.q = 0, st.u = 0, st.v = 0;
    rotate_unit_vector(n, st.s, theta);
    double r = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int k = 0; k < 3; ++k) n[k] = n[k] / r;
    r = std::sqrt(st.s[0] * st.s[0] + st.s[1] * st.s[1] + st.s[2] * st.s[2]);
    for (int k = 0; k < 3; ++k) st.s[k] = st.s[k] / r;
    return true;
}

// polarization_randomorient_scatsource: the Stokes vector src that
// species s scatters towards nobs (Q about sobs), per unit density, from
// a photon (e, st) travelling along n; false where Fortran stops. jmu:
// if not null, the mu bracket to try first, and then the one found
RADMC_HD bool pol_scatsource(const ScatTable &t,
    int                                       inu,
    int                                       s,
    double                                    e,
    const Stokes                             &st,
    const double                              n[3],
    const double                              nobs[3],
    const double                              sobs[3],
    double                                    src[4],
    int                                      *jmu = nullptr) {
    if (!unit_pair(n, st.s) || !unit_pair(nobs, sobs)) return false;
    const bool pol   = !(st.q == 0 && st.u == 0 && st.v == 0);
    double     sc[3] = {n[1] * nobs[2] - n[2] * nobs[1],
        n[2] * nobs[0] - n[0] * nobs[2],
        n[0] * nobs[1] - n[1] * nobs[0]};
    double     slen  = sc[0] * sc[0] + sc[1] * sc[1] + sc[2] * sc[2];
    if (slen < 1e-14) {
        if (!make_s_vector(n, sc)) return false;
    } else {
        slen = std::sqrt(slen);
        for (int k = 0; k < 3; ++k) sc[k] = sc[k] / slen;
    }
    const double inp = sc[0] * n[0] + sc[1] * n[1] + sc[2] * n[2];
    if (std::fabs(inp) > 1e-6) return false;
    const double *ss = st.s;
    double        E = e, Q = st.q, U = st.u, V = st.v;
    if (pol) {
        const double cosa  = sc[0] * ss[0] + sc[1] * ss[1] + sc[2] * ss[2];
        const double sina  = (ss[1] * sc[2] - ss[2] * sc[1]) * n[0] +
                             (ss[2] * sc[0] - ss[0] * sc[2]) * n[1] +
                             (ss[0] * sc[1] - ss[1] * sc[0]) * n[2];
        const double cos2a = cosa * cosa - sina * sina, sin2a = 2 * sina * cosa;
        Q = st.q * cos2a + st.u * sin2a;
        U = -st.q * sin2a + st.u * cos2a;
    }
    const int    nmu = t.mui.n0;
    const double mu  = n[0] * nobs[0] + n[1] * nobs[1] + n[2] * nobs[2];
    const int    j =
        jmu ? hunt(&t.mui(0), nmu, mu, *jmu) : hunt(&t.mui(0), nmu, mu);
    if (jmu) *jmu = j;
    if (j < 1 || j >= nmu) return false;
    const double eps  = (mu - t.mui(j - 1)) / (t.mui(j) - t.mui(j - 1));
    const double eps1 = 1 - eps;
    if (eps < 0 || eps > 1) return false;
    auto zz = [&](int k) {
        const double *z = t.z(inu, k, s);
        return eps1 * z[j - 1] + eps * z[j];
    };
    if (pol) {
        const double z11 = zz(0), z12 = zz(1), z22 = zz(2), z33 = zz(3),
                     z34 = zz(4), z44 = zz(5);
        src[0] = z11 * E + z12 * Q;
        src[1] = z12 * E + z22 * Q;
        src[2] = z33 * U + z34 * V;
        src[3] = -z34 * U + z44 * V;
    } else {
        const double z11 = zz(0), z12 = zz(1);
        src[0] = z11 * E, src[1] = z12 * E, src[2] = 0, src[3] = 0;
    }
    const double cosa  = sc[0] * sobs[0] + sc[1] * sobs[1] + sc[2] * sobs[2];
    const double sina  = (sc[1] * sobs[2] - sc[2] * sobs[1]) * nobs[0] +
                         (sc[2] * sobs[0] - sc[0] * sobs[2]) * nobs[1] +
                         (sc[0] * sobs[1] - sc[1] * sobs[0]) * nobs[2];
    const double cos2a = cosa * cosa - sina * sina, sin2a = 2 * sina * cosa;
    const double sq = src[1], su = src[2];
    src[1] = sq * cos2a + su * sin2a;
    src[2] = -sq * sin2a + su * cos2a;
    return true;
}

// The thermal emission of aligned grains (alignment_mode > 0):
// mc_align_mu and, as (munr, the rest), mc_align_orth, _para, _opcumul
// (munr, mc_nrfreq, nspec)
struct AlignTable {
    TableView<double> mu{}, orth{}, para{}, opcumul{};
    int               nf = 0; // mc_nrfreq
};

// polarization_random_aligned_thermemis for species s at frequency inu,
// in a cell with alignment direction dir and efficiency eff: direction n
// and Stokes state st for E = 1 (montecarlo_aligned_randomphot scales
// it); false where Fortran stops
template <class Rng>
RADMC_HD bool aligned_emission(const AlignTable &a,
    Rng                                         &rng,
    int                                          inu,
    int                                          s,
    const double                                 dir[3],
    double                                       eff,
    double                                       n[3],
    Stokes                                      &st) {
    const int     nmu = a.mu.n0, c = inu + a.nf * s;
    const double *orth = &a.orth(0, c), *para = &a.para(0, c);
    const double *cum   = &a.opcumul(0, c);
    double        dummy = dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2];
    if (std::fabs(dummy - 1) > 1e-5) return false;
    double    rn  = rng.uniform();
    const int imu = hunt(cum, nmu, rn);
    if (imu < 1 || imu >= nmu) return false;
    const double eps = (rn - cum[imu - 1]) / (cum[imu] - cum[imu - 1]);
    double       mu  = (1 - eps) * a.mu(imu - 1) + eps * a.mu(imu);
    rn               = rng.uniform();
    if (rn >= 0.5) mu = -mu;
    const double phi = rng.uniform() * 6.28318530717958647692528676656;
    double       perp[3];
    if (!make_s_vector(dir, perp)) return false;
    rotate_unit_vector(perp, dir, phi);
    for (int k = 0; k < 3; ++k)
        n[k] = mu * dir[k] + std::sqrt(1 - mu * mu) * perp[k];
    dummy = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    if (std::fabs(dummy - 1) > 1e-5) return false;
    dummy = n[0] * dir[0] + n[1] * dir[1] + n[2] * dir[2];
    for (int k = 0; k < 3; ++k) st.s[k] = dir[k] - dummy * n[k];
    dummy =
        std::sqrt(st.s[0] * st.s[0] + st.s[1] * st.s[1] + st.s[2] * st.s[2]);
    if (dummy > 1e-5) {
        for (int k = 0; k < 3; ++k) st.s[k] = st.s[k] / dummy;
    } else if (!make_s_vector(n, st.s)) return false;
    double or_ = (1 - eps) * orth[imu - 1] + eps * orth[imu];
    double pa  = (1 - eps) * para[imu - 1] + eps * para[imu];
    dummy      = or_ + pa;
    if (dummy <= 0) return false;
    or_  = or_ / dummy;
    pa   = pa / dummy;
    st.q = eff * (or_ - pa), st.u = 0, st.v = 0;
    return true;
}

} // namespace radmc
