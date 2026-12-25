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
    RADMC_HD int      nspec() const { return rho.ncomp; }
};

// sources_get_src_alp at frequency inu in cell c (>= 0): the extinction
// alp and the source function src[0..ns-1] (with aligned grains without
// the dust's absorption and thermal emission, as Fortran)
RADMC_HD void
src_alp(const Formal &f, int c, int inu, double *src, double &alp) {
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
    for (int k = 0; k < f.ns; ++k) src[k] = j[k] / (a + 1e-199);
    alp = a;
}

// One first-order step over ds at frequency inu in cell c of the
// intensity I (Stokes component k at I[k * f.nfr])
RADMC_HD void
formal_step(const Formal &f, int c, int inu, double ds, double *I) {
    double src[4], alp;
    src_alp(f, c, inu, src, alp);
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
RADMC_HD void
aligned_step(const Formal &f, int c, int inu, double ds, double *I) {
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
    src_alp(f, c, inu, src, alp);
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
    double                               &anu) {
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
}

// camera_serial_raytrace's second-order step over ds between the previous
// point (sp, jp, ap: snu, jnu, anu) and this one (sc, jc, ac), on I
// (component k at I[k * f.nfr]), mode 1
RADMC_HD void second_step(const Formal &f,
    double                              ds,
    const double                       *sp,
    const double                       *jp,
    double                              ap,
    const double                       *sc,
    const double                       *jc,
    double                              ac,
    double                             *I) {
    const double dtau = 0.5 * (ap + ac) * ds;
    double       th[4], q[4], xp, ax, bx;
    for (int k = 0; k < f.ns; ++k) th[k] = 0.5 * (jp[k] + jc[k]) * ds;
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
            q[k] = std::copysign(std::fmin(std::fabs(q[k]), std::fabs(th[k])),
                th[k]);
    }
    for (int k = 0; k < f.ns; ++k) I[k * f.nfr] = xp * I[k * f.nfr] + q[k];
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
            vertex_srcalp(f, s.icross, c, r.cell, r.pos, sc, ac);
            for (int k = 0; k < 4; ++k) {
                if (f.interpol_jnu) jc[k] = sc[k], sc[k] = jc[k] / (ac + 1e-99);
                else jc[k] = sc[k] * (ac + 1e-99);
            }
            const double dtau = 0.5 * (ap + ac) * ds;
            if (c < 0) {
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
        else if (c >= 0)
            for (int inu = inu0; inu <= inu1; inu += step) {
                if (f.mode == 1 && f.aligned)
                    aligned_step(f, c, inu, ds, intensity + inu);
                else if (f.mode == 1)
                    formal_step(f, c, inu, ds, intensity + inu);
                else {
                    double src[4], alp;
                    src_alp(f, c, inu, src, alp);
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
        dsend = dsend - ds;
    }
    if (spher) return celldxmin;
    return (f.grid.xi[0][1] - f.grid.xi[0][0]) / double(1 << deepest);
}

} // namespace radmc
