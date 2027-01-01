// The camera's formal solution, first order: camera_serial_raytrace (camera
// module) with camera_secondorder off, in each camera_tracemode, and the
// dust and gas continuum (free-free, gascont_addto_jnu_alpnu) parts of
// sources_get_src_alp (sources module), with the same arithmetic.
// Cartesian and spherical grids, regular or oct-tree, stars as spheres. Not
// yet: thermal boundaries, lines, the 2-D scattering mode. With
// Stokes vectors (camera_stokesvector) and aligned grains
// (pol_integrate_rt_aligned); second order (camera_secondorder) from
// Fortran's values at the cell corners (sources_compute_snualphanu_at_
// vertices). What only Fortran can compute per cell (stellar
// sources, userdef_srcalp) it computes, and the engine reads.
#pragma once

#include <cmath>
#include <radmc/field.hpp>
#include <radmc/hunt.hpp>
#include <radmc/lines.hpp>
#include <radmc/octree.hpp>
#include <radmc/raytrace.hpp>
#include <radmc/table.hpp>
#ifdef RADMC_USERDEF_DEVICE_HEADER // radmc_userdef_levelpop
                                   // (RADMC_USERDEF_DEVICE)
#include RADMC_USERDEF_DEVICE_HEADER
#endif

namespace radmc {

struct Formal {
    RegularGrid       grid;
    Octree            tree{}; // if has_tree (tree.base == grid)
    bool              has_tree = false;
    const double     *freq;      // the camera's frequencies
    CellView<double>  rho, temp; // dustdens, dusttemp (nspec, ncells)
    // sources_dustkappa_a, _s (nfreq, nspec) at those frequencies (kappa_s
    // 0 without scattering)
    TableView<double> kappa_a, kappa_s;
    // Scattering source mcscat_scatsrc_iquv(:, :, 1:ns, dir) of this view,
    // as (n0, scat_nc * ns): n0 = 1 (camera_mcscat_monochromatic) for any
    // frequency; absent: no scattering (scattering_mode 0)
    TableView<double> scatsrc{};
    std::size_t       scat_nc = 0; // its cells per component (nrcellsmax)
    // Stokes components per ray: 1 (I), 4 (I, Q, U, V); a ray's intensity
    // is (nfr, ns)
    int               ns      = 1;
    std::size_t       nfr     = 0;
    // aligned grains (alignment_mode): sources_align_mu (munr),
    // _orth, _para (munr, nfr * nspec), grainalign_dir (3), _eff;
    // camera_dir, camera_svec
    bool              aligned = false;
    TableView<double> amu{}, aorth{}, apara{};
    CellView<double>  adir{}, aeff{};
    double            odir[3]{}, osvec[3]{};
    // second order (one frequency): sources_vertex_snu (nvertices, ns) and
    // _anu (nvertices, 1) at it, amr_cell_corners (8, ncells) of an
    // oct-tree, amr_xdim, _ydim, _zdim, sources_interpol_jnu
    bool              second = false, interpol_jnu = true;
    TableView<double> vsnu{}, vanu{};
    TableView<int>    corners{};
    int               dim[3]  = {1, 1, 1};
    double            maxdphi = 0; // spherical: camera_maxdphi (maxdeltasina)
    // stars as spheres (star k = sphere k); a ray crossing one takes its
    // light, starlight (nfreq, nstars) at the camera's frequencies, if
    // incl_stars (camera_incl_stars), else nothing there
    Spheres           spheres{};
    int               incl_stars = 0;
    TableView<double> starlight{};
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
    // lines (rt_incl_lines, lines_serial_addto_jnu_alpnu, Gaussian profile):
    // the active lines (4, nact): ispec, iline, and for species with level
    // data the populations of the upper and lower level, as the index in
    // levelpop's subset (stored populations; -1: not stored, Fortran's
    // 1e90) or, ltefly (lines_mode -1), the level; turb (microturbulence)
    // absent: 1e-30. tgas also for the lines. flags[0..2]: set to 1 where
    // Fortran sets lines_maser_warning, lines_pfunc_outofrange, or stops
    // (a temperature beyond a partition table).
    bool              lines = false, ltefly = false;
    LineData          ld{};
    TableView<double> nu0{}, aud{}, umass{}, lleup{}, lledown{}, llgup{};
    TableView<double> llgdown{};
    TableView<int>    active{}, levelup{}, leveldown{};
    CellView<double>  levelpop{}, vel{}, turb{}, ndens{};
    CellView<double>  maser{}; // lines_mode -3, -4: masers in the cell
    // the Voigt profile (lines_profile 1) with the cells' Lorentz widths
    // (userdef_compute_lorentz_delta); populations from the device hook
    // radmc_userdef_levelpop at each segment's midpoint (lines_mode -2)
    bool              voigt = false, devpop = false;
    CellView<double>  lorentz{};
    // Doppler catching (second order): the line state at the corners,
    // vline(ivt, k): sources_vertex_doppler, _turb, _temp, then the active
    // lines' _line_nup and _line_ndown; camera_catch_doppler_resolution,
    // lines_widthmargin, and the lines_ray_lorentz_delta(1) Fortran's
    // Voigt profile reads there (the last cell's)
    bool              dopp = false;
    TableView<double> vline{};
    double            dopp_res = 0, widthmargin = 0, lorentz0 = 0;
    int               nsubmax = 0; // levelpop: (nsubmax, nspec) per cell
    int              *flags   = nullptr;
    RADMC_HD int      nspec() const { return rho.ncomp; }
};

constexpr int max_line_species = 16;

// The line state of a ray segment from p0 to p1 in cell c, along dir:
// sources_get_src_alp's lines_ray_temp, _turb, _doppler, and the
// partition function of each species where Fortran interpolates it per
// segment (linelist species; with ltefly the others too); per species the
// line width a and the |nu - nu0 (1 + dopp)| / nu0 beyond which a line's
// profile is exactly 0; ln (if set): the active lines' terms below

// An active line's terms of lines_serial_addto_jnu_alpnu that do not depend
// on frequency: n0, dopp n0, far n0; for the Gaussian n0 a and a n0
// sqrt(pi), for Voigt its alpha and y; const1 n0, A_ud, n_up and
// B_du n_down - B_ud n_up. Computed once per segment for up to
// max_seg_lines active lines, else for each frequency.
struct LineTerm {
    double n0, dn0, far, w, den, cn0, aud, nup, q;
};
constexpr int max_seg_lines = 64;

struct LineSeg {
    double temp, turb, dopp, pf[max_line_species], av[max_line_species],
        far[max_line_species], mid[3];
    const LineTerm *ln = nullptr;
};

constexpr double line_hh = 6.6262000e-27, line_cc = 2.9979245800000e10;
constexpr double line_sqrtpi = 1.772453850905515881919;

// the terms of active line k that the profile's cut-off needs
RADMC_HD void
line_geo(const Formal &f, const LineSeg &g, int c, std::size_t k, LineTerm &t) {
    const int    s = f.active(0, k), l = f.active(1, k);
    const double n0 = f.nu0(l, s), av = g.av[s];
    t.n0 = n0, t.dn0 = g.dopp * n0, t.far = g.far[s] * n0;
    if (f.voigt) { // Fortran's case(1)
        t.w   = line_cc / av / n0;
        t.den = t.w * f.lorentz(c);
    } else t.w = n0 * av, t.den = av * n0 * line_sqrtpi;
}

// the rest: the populations and the Einstein coefficients
RADMC_HD void
line_pop(const Formal &f, const LineSeg &g, int c, std::size_t k, LineTerm &t) {
    constexpr double pi     = 3.14159265358979323846264338328;
    constexpr double const1 = line_hh / (4 * pi);
    constexpr double const2 = line_cc * line_cc / (2 * line_hh);
    constexpr double hck    = double(1.4387519f); // lines_compute_ltepop's
    const int        s = f.active(0, k), l = f.active(1, k);
    const double     n0 = t.n0;
    double           nup, ndown, gratio;
    if (f.ld.fullmolec(s)) {
        const int u = f.levelup(l, s) - 1, w = f.leveldown(l, s) - 1;
        auto      pop = [&](int i, int lev) {
#ifdef RADMC_USERDEF_DEVICE_HEADER
            if (f.devpop) // 1-based, as userdef_compute_levelpop's
                return radmc_userdef_levelpop(s + 1,
                    lev + 1,
                    c + 1,
                    g.mid[0],
                    g.mid[1],
                    g.mid[2],
                    f.ndens(c, s));
#endif
            if (f.ltefly) {
                const double dek =
                    hck * (f.ld.energy(lev, s) - f.ld.energy(0, s));
                return f.ndens(c, s) / g.pf[s] * std::exp(-dek / g.temp) *
                       f.ld.gdeg(lev, s);
            }
            return i < 0 ? 1e90 : f.levelpop(c, i + f.nsubmax * s);
        };
        nup    = pop(f.active(2, k), u);
        ndown  = pop(f.active(3, k), w);
        gratio = f.ld.gdeg(u, s) / f.ld.gdeg(w, s);
    } else { // lines_linelist_compute_ltepop
        const double dm = f.ndens(c, s) / g.pf[s];
        nup             = dm * std::exp(-(1.4387519 * f.lleup(l, s)) / g.temp) *
                          f.llgup(l, s);
        ndown  = dm * std::exp(-(1.4387519 * f.lledown(l, s)) / g.temp) *
                 f.llgdown(l, s);
        gratio = f.llgup(l, s) / f.llgdown(l, s);
    }
    t.cn0 = const1 * n0, t.aud = f.aud(l, s), t.nup = nup;
    const double bud = t.aud * const2 / (n0 * n0 * n0);
    const double bdu = bud * gratio;
    t.q              = bdu * ndown - bud * nup;
}

RADMC_HD LineSeg line_seg(const Formal &f,
    int                                 c,
    const double                        p0[3],
    const double                        p1[3],
    const double                        dir[3]) {
    constexpr double cc = 2.9979245800000e10;
    LineSeg          g;
    g.temp          = f.tgas(c);
    g.turb          = f.turb.data ? f.turb(c) : 1e-30;
    const double *v = &f.vel(c, 0);
    double        d;
    if (f.grid.coord < 100) d = v[0] * dir[0] + v[1] * dir[1] + v[2] * dir[2];
    else { // v_r, v_theta, v_phi at the segment's midpoint
        const double x = 0.5 * (p1[0] + p0[0]), y = 0.5 * (p1[1] + p0[1]);
        const double z  = 0.5 * (p1[2] + p0[2]);
        d               = x * x + y * y;
        const double rl = std::sqrt(d + z * z) + 1e-90;
        d               = std::sqrt(d) + 1e-90;
        const double cp = x / d, sp = y / d, ct = z / rl, st = d / rl;
        d               = st * v[0] + ct * v[1];
        const double vx = cp * d - sp * v[2], vy = sp * d + cp * v[2];
        const double vz = ct * v[0] - st * v[1];
        d               = vx * dir[0] + vy * dir[1] + vz * dir[2];
    }
    g.dopp = d / cc;
    for (int k = 0; k < 3; ++k) g.mid[k] = 0.5 * (p1[k] + p0[k]);
    constexpr double kk = 1.3807e-16;
    for (int s = 0; s < f.ld.nspec(); ++s) {
        g.av[s]   = std::sqrt(g.turb * g.turb + 2 * kk * g.temp / f.umass(s));
        g.far[s]  = 27.32 * g.av[s] / cc * (1 + 1e-6); // > sqrt(746) a / cc
        // linelist species always; with ltefly those with level data that
        // have active lines (lines_compute_ltepop_subset returns before)
        bool need = !f.ld.fullmolec(s);
        for (std::size_t k = 0; f.ltefly && !need && k < f.active.n1; ++k)
            need = f.active(0, k) == s;
        g.pf[s] = 1;
        if (!need) continue;
        const int k = partition(f.ld, s, g.temp, g.pf[s]);
        if (k == PFUNC_ABOVE) f.flags[2] = 1;
        else if (k == PFUNC_BELOW) f.flags[1] = 1;
    }
    return g;
}

// lines_serial_addto_jnu_alpnu at frequency nu: adds the active lines to
// the emissivity j and the extinction a. A line whose profile exp(-x^2)
// is exactly 0 (x^2 > 746) adds exactly 0 and is skipped.
RADMC_HD void add_lines(const Formal &f,
    const LineSeg                    &g,
    int                               c,
    double                            nu,
    double                           &j,
    double                           &a) {
    constexpr double cc = line_cc, sqrtpi = line_sqrtpi;
    if (f.maser.data && f.maser(c) != 0) f.flags[0] = 1; // its populations
    for (std::size_t k = 0; k < f.active.n1; ++k) {
        LineTerm        tk;
        const LineTerm &t = g.ln ? g.ln[k] : tk;
        if (!g.ln) line_geo(f, g, c, k, tk);
        const double dnu = nu - t.n0 - t.dn0;
        // the Gaussian's terms there are exactly 0; Voigt's wings are not
        if (!f.voigt && std::fabs(dnu) > t.far) continue;
        const double x = cc * dnu / t.w;
        if (!f.voigt && x * x > 746) continue;
        if (!g.ln) line_pop(f, g, c, k, tk);
        double phi;
        if (f.voigt) phi = (t.w / sqrtpi) * voigt_humlicek(t.w * dnu, t.den);
        else phi = std::exp(-(x * x)) * cc / t.den;
        const double cp = t.cn0 * phi;
        j               = j + cp * t.aud * t.nup;
        double dum      = cp * t.q;
        if (dum < 0) dum = 1e-60, f.flags[0] = 1;
        a = a + dum;
    }
}

// sources_get_src_alp at frequency inu in cell c (>= 0): the extinction
// alp and the source function src[0..ns-1] (with aligned grains without
// the dust's absorption and thermal emission, as Fortran)
RADMC_HD void src_alp(const Formal &f,
    int                             c,
    int                             inu,
    double                         *src,
    double                         &alp,
    const LineSeg                  *g = nullptr) {
    if (f.calp.data) {
        const int i = inu - f.cinu0;
        for (int k = 0; k < f.ns; ++k) src[k] = f.csrc(c, i * f.ns + k);
        alp = f.calp(c, i);
        return;
    }
    double a = 0, j[4] = {0, 0, 0, 0};
    if (f.aligned)
        for (int k = 0; k < f.nspec(); ++k)
            a = a + f.rho(c, k) * f.kappa_s(inu, k);
    else {
        for (int k = 0; k < f.nspec(); ++k)
            a = a + f.rho(c, k) * f.kappa_a(inu, k) +
                f.rho(c, k) * f.kappa_s(inu, k);
        for (int k = 0; k < f.nspec(); ++k)
            j[0] = j[0] + f.rho(c, k) * f.kappa_a(inu, k) *
                              bplanck(f.temp(c, k), f.freq[inu]);
    }
    if (f.scatsrc.a) {
        const std::size_t i = f.scatsrc.n0 == 1 ? 0 : inu;
        for (int k = 0; k < f.ns; ++k)
            j[k] = j[k] + f.scatsrc(i, c + f.scat_nc * k);
    }
    if (f.ff) { // Gordon & Sorochenko (2002) Eq. 2.96, as Fortran writes it
        const double t = f.tgas(c), nu = f.freq[inu];
        const double al = 0.2120 * f.ne(c) * f.ni(c) * std::pow(nu, -2.1) *
                          std::pow(t, -1.35);
        a               = a + al;
        j[0]            = j[0] + al * bplanck(t, nu);
    }
    if (g) add_lines(f, *g, c, f.freq[inu], j[0], a);
    for (int k = 0; k < f.ns; ++k) src[k] = j[k] / (a + 1e-199);
    alp = a;
}

// One first-order step over ds at frequency inu in cell c of the
// intensity I (Stokes component k at I[k * f.nfr])
RADMC_HD void formal_step(const Formal &f,
    int                                 c,
    int                                 inu,
    double                              ds,
    double                             *I,
    const LineSeg                      *g = nullptr) {
    double src[4], alp;
    src_alp(f, c, inu, src, alp, g);
    double xp = alp * ds, xp1;
    if (xp > 1e-4) {
        xp  = std::exp(-xp);
        xp1 = 1 - xp;
    } else {
        xp1 = xp;
        xp  = std::exp(-xp);
    }
    for (int k = 0; k < f.ns; ++k)
        I[k * f.nfr] = xp * I[k * f.nfr] + xp1 * src[k];
}

// pol_integrate_rt_aligned: formal_step of aligned grains (their
// absorption and thermal emission per polarization, along camera_dir with
// camera_svec), as Fortran writes it. The bridge sees to the inputs where
// Fortran stops (unit vectors, a mu grid from 1 to 0).
RADMC_HD void aligned_step(const Formal &f,
    int                                  c,
    int                                  inu,
    double                               ds,
    double                              *I,
    const LineSeg                       *g = nullptr) {
    const double *ad = &f.adir(c, 0), *dir = f.odir, *sv = f.osvec;
    double        cosb = ad[0] * dir[0] + ad[1] * dir[1] + ad[2] * dir[2];
    double        sa[3];
    for (int d = 0; d < 3; ++d) sa[d] = ad[d] - cosb * dir[d];
    const double l = std::sqrt(sa[0] * sa[0] + sa[1] * sa[1] + sa[2] * sa[2]);
    for (int d = 0; d < 3; ++d) sa[d] = l < 1e-8 ? sv[d] : sa[d] / l;
    cosb = std::fabs(cosb);
    if (cosb >= 1) cosb = 0.999999;
    const int     nmu = int(f.amu.n0);
    const double *mu  = &f.amu(0, 0);
    int           iop = hunt(mu, nmu, cosb); // 1-based, as Fortran's
    if (iop >= nmu) iop = nmu - 1;           // cosb == mu(munr)
    const double      eps  = (cosb - mu[iop - 1]) / (mu[iop] - mu[iop - 1]);
    const double      cosa = sa[0] * sv[0] + sa[1] * sv[1] + sa[2] * sv[2];
    const double      sina = (sv[1] * sa[2] - sv[2] * sa[1]) * dir[0] +
                             (sv[2] * sa[0] - sv[0] * sa[2]) * dir[1] +
                             (sv[0] * sa[1] - sv[1] * sa[0]) * dir[2];
    const double      c2 = cosa * cosa - sina * sina, s2 = 2 * sina * cosa;
    const std::size_t n = f.nfr;
    double            src[4], alp;
    src_alp(f, c, inu, src, alp, g);
    double iq[4] = {I[0],
        I[n] * c2 + I[2 * n] * s2,
        -I[n] * s2 + I[2 * n] * c2,
        I[3 * n]};
    double o[4]  = {0.5 * (iq[0] + iq[1]), 0.5 * (iq[0] - iq[1]), iq[2], iq[3]};
    double jq[4] = {src[0],
        src[1] * c2 + src[2] * s2,
        -src[1] * s2 + src[2] * c2,
        src[3]};
    for (int k = 0; k < 4; ++k) jq[k] = jq[k] * alp;
    double jo[4] = {0.5 * (jq[0] + jq[1]), 0.5 * (jq[0] - jq[1]), jq[2], jq[3]};
    double ao[4] = {alp, alp, alp, alp};
    const double e = f.aeff(c), e1 = 1 - e;
    for (int s = 0; s < f.nspec(); ++s) {
        const std::size_t j  = inu + n * s;
        const double      ab = f.rho(c, s) * f.kappa_a(inu, s);
        const double      orth =
            ab * ((1 - eps) * f.aorth(iop - 1, j) + eps * f.aorth(iop, j));
        const double para =
            ab * ((1 - eps) * f.apara(iop - 1, j) + eps * f.apara(iop, j));
        const double oe = e * orth + e1 * ab, pe = e * para + e1 * ab;
        const double dum = 0.5 * (oe + pe);
        ao[0] = ao[0] + oe, ao[1] = ao[1] + pe;
        ao[2] = ao[2] + dum, ao[3] = ao[3] + dum;
        const double bpl = bplanck(f.temp(c, s), f.freq[inu]);
        jo[0] = jo[0] + 0.5 * oe * bpl, jo[1] = jo[1] + 0.5 * pe * bpl;
    }
    for (int k = 0; k < 4; ++k) {
        const double sn = jo[k] / (ao[k] + 1e-40), xp = ao[k] * ds;
        const double ex = std::exp(-xp);
        o[k]            = ex * o[k] + (xp < 1e-5 ? xp : 1 - ex) * sn;
    }
    I[0]           = o[0] + o[1];
    const double q = o[0] - o[1];
    I[n] = q * c2 - o[2] * s2, I[2 * n] = q * s2 + o[2] * c2, I[3 * n] = o[3];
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

// Mode -3 over dtau from p to q: the optical depth tau (in
// intensity) reaches taustop, then xyz becomes the point where it does,
// by linear interpolation, and taustop 1e91; -1e91 if taustop <= 0.
// Where the interpolation falls outside the step (Fortran: STOP 9223)
// taustop becomes bad_taustop.
RADMC_HD void    tau_step(double dtau,
    const double              p[3],
    const double              q[3],
    double                   &tau,
    double                   &taustop,
    double                   *xyz) {
    const double next = tau + dtau;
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

// sources_find_srcalp_interpol: snu[0..ns-1] and anu at pos after a step
// from cell c to next that crossed face icross (amrray_icross): bilinear
// on that face of the cell left (icross > 0) or entered (< 0), trilinear
// inside c (0; outside the grid snu 0, anu 1e-99), from the corner values,
// in Fortran's order
RADMC_HD void vertex_srcalp(const Formal &f,
    int                                   icross,
    int                                   c,
    int                                   next,
    const double                          pos[3],
    double                               *snu,
    double                               &anu,
    double                               *line = nullptr) {
    int idx = c, face = icross;
    if (face < 0) idx = next, face = -face;
    for (int k = 0; k < 4; ++k) snu[k] = 0;
    if (face == 0 && c < 0) {
        anu = 1e-99;
        return;
    }
    double q[3], lo[3], hi[3], e[3], e1[3];
    if (f.grid.coord >= 100) rthphi(pos, q);
    else q[0] = pos[0], q[1] = pos[1], q[2] = pos[2];
    int i[3] = {idx % f.grid.n[0],
        idx / f.grid.n[0] % f.grid.n[1],
        idx / (f.grid.n[0] * f.grid.n[1])};
    if (f.has_tree) f.tree.bounds(f.tree.node[idx], lo, hi);
    else
        for (int d = 0; d < 3; ++d)
            lo[d] = f.grid.xi[d][i[d]], hi[d] = f.grid.xi[d][i[d] + 1];
    for (int d = 0; d < 3; ++d) {
        e[d]  = f.dim[d] ? (q[d] - lo[d]) / (hi[d] - lo[d]) : 0;
        e1[d] = f.dim[d] ? 1 - e[d] : 1;
    }
    // the corner at offsets (0/1 per dimension; 0 along an inactive one)
    const int nnx = f.grid.n[0] + f.dim[0], nny = f.grid.n[1] + f.dim[1];
    auto      vt = [&](int ox, int oy, int oz) {
        ox *= f.dim[0], oy *= f.dim[1], oz *= f.dim[2];
        if (f.has_tree) return f.corners(ox + 2 * oy + 4 * oz, idx) - 1;
        return i[0] + ox + ((i[1] + oy) + (i[2] + oz) * nny) * nnx;
    };
    auto interp = [&](const double *v) {
        if (face == 0)
            return e1[0] * (e1[2] * (e1[1] * v[vt(0, 0, 0)] +
                                        e[1] * v[vt(0, 1, 0)]) +
                               e[2] * (e1[1] * v[vt(0, 0, 1)] +
                                          e[1] * v[vt(0, 1, 1)])) +
                   e[0] * (e1[2] * (e1[1] * v[vt(1, 0, 0)] +
                                       e[1] * v[vt(1, 1, 0)]) +
                              e[2] * (e1[1] * v[vt(1, 0, 1)] +
                                         e[1] * v[vt(1, 1, 1)]));
        // the face's dimension d at side h; the other two inner (a), outer (b)
        const int d = (face - 1) / 2, h = (face - 1) % 2;
        const int a = d == 0 ? 1 : 0, b = d == 2 ? 1 : 2;
        auto      V = [&](int ia, int ib) {
            int o[3];
            o[d] = h, o[a] = ia, o[b] = ib;
            return v[vt(o[0], o[1], o[2])];
        };
        return e1[b] * (e1[a] * V(0, 0) + e[a] * V(1, 0)) +
               e[b] * (e1[a] * V(0, 1) + e[a] * V(1, 1));
    };
    for (int k = 0; k < f.ns; ++k) snu[k] = interp(&f.vsnu(0, k));
    anu = interp(&f.vanu(0, 0));
    if (line) // outside the grid Fortran leaves it as it was
        for (std::size_t k = 0; k < f.vline.n1; ++k)
            line[k] = interp(&f.vline(0, k));
}

// camera_serial_raytrace's second-order step over ds / n between the
// previous point (sp, jp, ap: snu, jnu, anu) and this one (sc, jc, ac), on
// I (component k at I[k * f.nfr]), mode 1; plain: Q, U, V capped as in
// Doppler catching (min, not by magnitude)
RADMC_HD void second_step(const Formal &f,
    double                              ds,
    const double                       *sp,
    const double                       *jp,
    double                              ap,
    const double                       *sc,
    const double                       *jc,
    double                              ac,
    double                             *I,
    double                              n     = 1,
    bool                                plain = false) {
    const double dtau = 0.5 * (ap + ac) * ds / n;
    double       th[4], q[4], xp, ax, bx;
    for (int k = 0; k < f.ns; ++k) th[k] = 0.5 * (jp[k] + jc[k]) * ds / n;
    if (dtau > 1e-6) {
        xp              = std::exp(-dtau);
        const double e0 = 1 - xp, e1 = dtau - e0;
        bx = e1 / dtau, ax = e0 - bx;
    } else ax = 0.5 * dtau, bx = 0.5 * dtau, xp = 1 - dtau;
    const double tiny = double(1e-9f); // Fortran's 1e-9 is single precision
    for (int k = 0; k < f.ns; ++k)
        q[k] = dtau > tiny ? ax * sp[k] + bx * sc[k] : th[k];
    if (f.ns == 1) q[0] = std::fmin(q[0], th[0]);
    else {
        if (q[0] > th[0]) {
            const double t = th[0] / q[0];
            for (int k = 0; k < 4; ++k) q[k] = q[k] * t;
        }
        for (int k = 1; k < 4; ++k)
            q[k] = plain ? std::fmin(q[k], th[k])
                         : std::copysign(
                               std::fmin(std::fabs(q[k]), std::fabs(th[k])),
                               th[k]);
    }
    for (int k = 0; k < f.ns; ++k) I[k * f.nfr] = xp * I[k * f.nfr] + q[k];
}

constexpr int max_dopp_lines = 8, dopp_state = 3 + 2 * max_dopp_lines;

// lines_jnu_anu_from_nup_ndown at nu: the active lines' extinction a and
// emissivity j from the line state v (doppler, turb, temp, nup, ndown)
RADMC_HD void
dopp_lines(const Formal &f, const double *v, double nu, double &a, double &j) {
    constexpr double hh = 6.6262000e-27, cc = 2.9979245800000e10;
    constexpr double kk = 1.3807e-16, pi = 3.14159265358979323846264338328;
    constexpr double sqrtpi = 1.772453850905515881919;
    constexpr double const1 = hh / (4 * pi), const2 = cc * cc / (2 * hh);
    const int        n = int(f.active.n1);
    a = j = 0;
    for (int k = 0; k < n; ++k) {
        const int    s = f.active(0, k), l = f.active(1, k);
        const double av = std::sqrt(v[1] * v[1] + 2 * kk * v[2] / f.umass(s));
        if (!(av > 0)) continue;
        const double n0 = f.nu0(l, s), dnu = nu - n0 - v[0] * n0;
        double       phi;
        if (f.voigt) {
            const double alpha = cc / av / n0;
            phi = (alpha / sqrtpi) *
                  voigt_humlicek(alpha * dnu, alpha * f.lorentz0);
        } else {
            const double x = cc * dnu / (n0 * av);
            phi            = std::exp(-(x * x)) * cc / (av * n0 * sqrtpi);
        }
        const double gratio = f.ld.fullmolec(s)
                                  ? f.ld.gdeg(f.levelup(l, s) - 1, s) /
                                        f.ld.gdeg(f.leveldown(l, s) - 1, s)
                                  : f.llgup(l, s) / f.llgdown(l, s);
        const double bud    = f.aud(l, s) * const2 / (n0 * n0 * n0);
        const double bdu = bud * gratio, nup = v[3 + k], ndown = v[3 + n + k];
        double       ab = const1 * n0 * (bdu * ndown - bud * nup);
        if (ab < 0) ab = 1e-60, f.flags[0] = 1;
        a = a + ab * phi;
        j = j + const1 * n0 * f.aud(l, s) * nup * phi;
    }
}

// camera_serial_raytrace's Doppler-catching step over ds from p to q (in
// a cell) at frequency inu: from the previous point (dust jp, ap, lines
// lp: anu, jnu, line state vp) to this one (jc, ac, lc, vc), in sub-steps
// where a line shifts across nu by more than camera_catch_doppler_resolution
// of its width; mode 1, -2 or -3 (taustop, xyz as tau_step). More than
// 10000 sub-steps: f.flags[2] (Fortran stops).
RADMC_HD void dopp_step(const Formal &f,
    int                               inu,
    double                            ds,
    const double                     *jp,
    double                            ap,
    const double                     *jc,
    double                            ac,
    const double                     *lp,
    const double                     *lc,
    const double                     *vp,
    const double                     *vc,
    const double                      p[3],
    const double                      q[3],
    double                           *I,
    double                           *taustop,
    double                           *xyz) {
    constexpr double kk = 1.3807e-16, cc = 2.9979245800000e10;
    const double     nu = f.freq[inu];
    const int        na = int(f.active.n1);
    int              n  = 0;
    for (int k = 0; k < na; ++k) {
        const int    s = f.active(0, k);
        const double t = std::fmin(vc[2], vp[2]);
        const double duc =
            (std::fmin(vc[1], vp[1]) + std::sqrt(2 * kk * t / f.umass(s))) / cc;
        const double margin = duc * f.widthmargin, resol = duc * f.dopp_res;
        const double n0 = f.nu0(f.active(1, k), s), a0 = n0 * (1 + vp[0]);
        const double a1 = n0 * (1 + vc[0]), lo = a1 > a0 ? a0 : a1;
        const double hi = a1 > a0 ? a1 : a0;
        if (hi - lo > resol * nu && hi > nu * (1 - margin) &&
            lo < nu * (1 + margin)) {
            const double x = (hi - lo) / (resol * nu + 1e-99) + 1;
            if (x >= 10001) {
                f.flags[2] = 1;
                return;
            }
            if (int(x) > n) n = int(x);
        }
    }
    double a = ap + lp[0], sp[4], jj[4], sc[4], jn[4], an;
    for (int k = 0; k < f.ns; ++k) jj[k] = jp[k];
    jj[0] = jp[0] + lp[1];
    for (int k = 0; k < f.ns; ++k) sp[k] = jj[k] / (a + 1e-99);
    const int nn = n > 0 ? n : 1;
    for (int i = 1; i <= nn; ++i) {
        const double e = (i * 1.0) / nn, e1 = 1 - e;
        double       la = lc[0], lj = lc[1], r0[3], r1[3];
        if (n == 0) {
            an = ac + la;
            for (int k = 0; k < f.ns; ++k) jn[k] = jc[k];
            jn[0] = jc[0] + lj;
        } else {
            double v[dopp_state];
            for (std::size_t k = 0; k < f.vline.n1; ++k)
                v[k] = e1 * vp[k] + e * vc[k];
            dopp_lines(f, v, nu, la, lj);
            an = e1 * ap + e * ac + la;
            for (int k = 0; k < f.ns; ++k) jn[k] = e1 * jp[k] + e * jc[k];
            jn[0] = e1 * jp[0] + e * jc[0] + lj;
        }
        for (int k = 0; k < f.ns; ++k) sc[k] = jn[k] / (an + 1e-99);
        if (f.mode == 1)
            second_step(f, ds, sp, jj, a, sc, jn, an, I, n ? n : 1, true);
        else {
            const double dtau =
                n ? 0.5 * (a + an) * ds / n : 0.5 * (a + an) * ds;
            if (f.mode == -3 && taustop && xyz) {
                const double e0 = (i * 1.0 - 1.0) / nn;
                for (int d = 0; d < 3; ++d)
                    r0[d] = n ? p[d] + e0 * (q[d] - p[d]) : p[d],
                    r1[d] = n ? p[d] + e * (q[d] - p[d]) : q[d];
                tau_step(dtau, r0, r1, I[0], *taustop, xyz);
            } else I[0] = I[0] + dtau;
        }
        a = an;
        for (int k = 0; k < f.ns; ++k) jj[k] = jn[k], sp[k] = sc[k];
    }
}

// The ray from pos along the unit vector dir towards an observer at
// distance (1e99: at infinity): adds what f.mode integrates in every cell
// it crosses to intensity[inu0..inu1] (which holds what enters the ray;
// Stokes component k at intensity[inu + k * f.nfr]),
// at Fortran's positions and path lengths: the emission, the dust column
// (at inu0 only, as Fortran; so step 1), the optical depth, or in mode -3
// the tau surface with taustop and xyz (3 per frequency), see tau_step
// (without them, the optical depth); with f.second at inu0 only, from the
// corner values (the dust column not). Returns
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
    // second order: snu, jnu, anu at the previous and the current point
    double sp[4] = {0, 0, 0, 0}, jp[4] = {0, 0, 0, 0}, ap = 0;
    double sc[4] = {0, 0, 0, 0}, jc[4] = {0, 0, 0, 0}, ac = 0;
    // Doppler catching: the lines' anu, jnu and the line state, previous
    // and current (Fortran starts them at 0)
    double lp[2] = {0, 0}, lc[2] = {0, 0}, vp[dopp_state], vc[dopp_state];
    for (int k = 0; k < dopp_state; ++k) vp[k] = vc[k] = 0;
    // the active lines' terms per segment: on the device those of the 32
    // lanes of a warp that trace one ray (step 32), in the warp's part of
    // the block's shared memory, each lane computing every 32nd line
#ifdef __CUDA_ARCH__
    __shared__ LineTerm lwarp[launch_block / 32][max_seg_lines];
    LineTerm           *lt   = step == 32 ? lwarp[threadIdx.x / 32] : nullptr;
    const int           lane = int(threadIdx.x % 32), nlane = 32;
#else
    LineTerm  lbuf[max_seg_lines], *lt = lbuf;
    const int lane = 0, nlane = 1;
#endif
    for (bool arrived = false; !arrived;) {
        const double  p[3] = {r.pos[0], r.pos[1], r.pos[2]};
        const int     c    = r.cell;
        const RayStep s =
            spher ? (f.has_tree ? next_crossing_spher(f.tree,
                                      f.faces,
                                      r,
                                      dsend,
                                      f.spheres,
                                      f.maxdphi)
                                : next_crossing_spher(f.grid,
                                      f.faces,
                                      r,
                                      dsend,
                                      f.spheres,
                                      f.maxdphi))
                  : (f.has_tree
                            ? next_crossing_cart(f.tree, r, dsend, f.spheres)
                            : next_crossing_cart(f.grid, r, dsend, f.spheres));
        if (stuck && s.nudges > max_corner_nudges) *stuck = true;
        // arrived where it stops inside a cell (at distance: a local
        // observer in the grid); spherical: once a ray outside does not
        // (re-)enter (it may cross the inner cavity) nor hit a star;
        // Cartesian: once it leaves the grid (a star beyond is not seen); a
        // ray outside once it misses the grid (even through a star) or
        // stops at distance, not where it reaches a star in front of it
        if (spher || c >= 0)
            arrived =
                (c >= 0 && s.icross == 0 && s.sphere == 0 && !s.maxphi) ||
                (spher ? c < 0 && r.cell < 0 && s.sphere == 0 : r.cell < 0);
        else arrived = s.icross >= 0 && (s.sphere == 0 || s.missed);
        if (spher) celldxmin = spher_celldx(f, r, celldxmin);
        else if (f.has_tree && !arrived && r.cell >= 0) {
            const int lev = f.tree.level[f.tree.node[r.cell]];
            if (lev > deepest) deepest = lev; // std::max is host-only
        }
        // the path length from the positions, as Fortran takes it
        const double ds = std::sqrt((r.pos[0] - p[0]) * (r.pos[0] - p[0]) +
                                    (r.pos[1] - p[1]) * (r.pos[1] - p[1]) +
                                    (r.pos[2] - p[2]) * (r.pos[2] - p[2]));
        if (s.sphere > 0) { // through a star: its light, or nothing
            if (f.incl_stars)
                for (int inu = inu0; inu <= inu1; inu += step) {
                    intensity[inu] = f.starlight(inu, s.sphere - 1);
                    for (int k = 1; k < f.ns; ++k)
                        intensity[inu + k * f.nfr] = 0;
                }
        } else if (f.second) {
            for (int k = 0; k < 4; ++k) sp[k] = sc[k], jp[k] = jc[k];
            ap = ac;
            if (f.dopp) {
                for (std::size_t k = 0; k < f.vline.n1; ++k) vp[k] = vc[k];
                lp[0] = lc[0], lp[1] = lc[1];
            }
            vertex_srcalp(f,
                s.icross,
                c,
                r.cell,
                r.pos,
                sc,
                ac,
                f.dopp ? vc : nullptr);
            for (int k = 0; k < 4; ++k) {
                if (f.interpol_jnu) jc[k] = sc[k], sc[k] = jc[k] / (ac + 1e-99);
                else jc[k] = sc[k] * (ac + 1e-99);
            }
            const double dtau = 0.5 * (ap + ac) * ds;
            if (c < 0) {
            } else if (f.dopp) {
                dopp_lines(f, vc, f.freq[inu0], lc[0], lc[1]);
                dopp_step(f,
                    inu0,
                    ds,
                    jp,
                    ap,
                    jc,
                    ac,
                    lp,
                    lc,
                    vp,
                    vc,
                    p,
                    r.pos,
                    intensity + inu0,
                    taustop ? taustop + inu0 : nullptr,
                    xyz ? xyz + 3 * inu0 : nullptr);
            } else if (f.mode == 1)
                second_step(f, ds, sp, jp, ap, sc, jc, ac, intensity + inu0);
            else if (f.mode == -3 && taustop && xyz)
                tau_step(dtau,
                    p,
                    r.pos,
                    intensity[inu0],
                    taustop[inu0],
                    xyz + 3 * inu0);
            else intensity[inu0] = intensity[inu0] + dtau;
        }
        // outside, Fortran's src = alp = dustdens = 0 leave it as it is
        else if (c >= 0 && f.mode == -1)
            for (int k = 0; k < f.nspec(); ++k)
                intensity[inu0] = intensity[inu0] + f.rho(c, k) * ds;
        else if (c >= 0) {
            LineSeg        lg;
            const LineSeg *g = nullptr;
            if (f.lines) lg = line_seg(f, c, p, r.pos, r.dir), g = &lg;
            if (f.lines && lt && f.active.n1 <= max_seg_lines) {
#ifdef __CUDA_ARCH__
                __syncwarp(); // the lanes are done with the last segment's
#endif
                for (std::size_t k = lane; k < f.active.n1; k += nlane)
                    line_geo(f, lg, c, k, lt[k]), line_pop(f, lg, c, k, lt[k]);
#ifdef __CUDA_ARCH__
                __syncwarp();
#endif
                lg.ln = lt;
            }
            for (int inu = inu0; inu <= inu1; inu += step) {
                if (f.mode == 1 && f.aligned)
                    aligned_step(f, c, inu, ds, intensity + inu, g);
                else if (f.mode == 1)
                    formal_step(f, c, inu, ds, intensity + inu, g);
                else {
                    double src[4], alp;
                    src_alp(f, c, inu, src, alp, g);
                    if (f.mode == -3 && taustop && xyz)
                        tau_step(alp * ds,
                            p,
                            r.pos,
                            intensity[inu],
                            taustop[inu],
                            xyz + 3 * inu);
                    else intensity[inu] = intensity[inu] + alp * ds;
                }
            }
        }
        dsend = dsend - ds;
    }
    if (spher) return celldxmin;
    return (f.grid.xi[0][1] - f.grid.xi[0][0]) / double(1 << deepest);
}

} // namespace radmc
