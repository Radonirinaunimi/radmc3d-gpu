// The monochromatic Monte Carlo for the mean intensity or the scattering
// source of images: do_monte_carlo_scattering (meanint, scatsrc),
// walk_full_path_scat and walk_cells_scat of montecarlo_module, with the
// same arithmetic and order of random numbers.
// Sources: stars, the dust's thermal emission, thermal boundaries, stellar
// sources and the external field; scattering isotropic,
// Henyey-Greenstein, tabulated or polarized (scattering_mode 1-5; the
// thermal emission of aligned grains);
// Cartesian and spherical grids, regular or oct-tree.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <radmc/emit.hpp>
#include <radmc/field.hpp>
#include <radmc/launch.hpp>
#include <radmc/philox.hpp>
#include <radmc/polarization.hpp>
#include <radmc/raytrace.hpp>
#include <radmc/sample.hpp>

namespace radmc {

constexpr int mc_max_species = 16;

// The model at one frequency inu of the Monte Carlo
struct Mono {
    RegularGrid       grid;
    Stars             stars; // lumcum: the driver's, see mono_setup
    Spheres           spheres;
    CellView<double>  rho, vol;         // dust density (nspec, ncells), volumes
    TableView<double> kappa_a, kappa_s; // (mc_nrfreq, nspec)
    TableView<double> thermcum;         // mc_cumulthermemis(ncells + 1)
    TableView<int>    cellindex;
    TableView<double> estar; // energy per photon, by star
    int               inu = 0, maxscat = -1;
    int     sel[2] = {1, 1000000000}; // selectscat_iscat_first, _last: tallied
                                      // only for these scatterings (1 = direct)
    Sources src{};
    double  esrc[5]{};    // energy per photon by source (pick_source)
    double  eall = 0;     // of all photons, not weighted
    double  cumlum[5]{};  // mc_cumlum1..5
    double  rellimit = 0; // exp(-mc_scat_maxtauabs)
    bool    weighted = true, mirror = false;
    Octree  tree{}; // if has_tree (tree.base == grid)
    bool    has_tree = false;
    SpherFaces        faces{};                // spherical grids
    int               scatmode = 1;           // scattering_mode, 1-5
    TableView<double> kappa_g{};              // (mc_nrfreq, nspec), mode 2
    PolTable          pol{};                  // modes 3-5 (pol.t: 3, 4)
    bool              aligned = false;        // alignment_mode > 0
    AlignTable        align{};                // if aligned, and the fields
    CellView<double>  aligndir{}, aligneff{}; // grainalign_dir, _eff
    std::uint64_t    *fail    = nullptr;      // photons where Fortran stops
    bool              scatsrc = false;        // tally the scattering source,
    double            obs[3]{};  // towards obs (mcscat_dirs(:, 1)),
    double            sobs[3]{}; // Q about sobs (mcscat_svec(:, 1))
    int nphi = 0; // dust_2daniso_nphi: tallies for nphi + 1 azimuths (0: off)
    std::uint64_t *events = nullptr; // scattering events (ieventcounttot)
    RADMC_HD int   nspec() const { return rho.ncomp; }
};

// n and s turned about the z axis by the angle of cosine c, sine si
RADMC_HD void rotate_z(double n[3], double s[3], double c, double si) {
    double x = n[0], y = n[1];
    n[0] = c * x - si * y, n[1] = si * x + c * y;
    x = s[0], y = s[1];
    s[0] = c * x - si * y, s[1] = si * x + c * y;
}

// The photon ends where Fortran would stop; counted in m.fail
RADMC_HD bool fail(const Mono &m) {
    if (m.fail) atomic_add(m.fail, std::uint64_t(1));
    return true;
}

// A species (0-based) by its share of the opacities a (alphacum of
// walk_cells_*); -1 where Fortran stops
template <class Rng>
RADMC_HD int pick_species(Rng &rng, const double *a, int ns) {
    double cum[mc_max_species + 1];
    cum[0] = 0;
    for (int k = 0; k < ns; ++k) cum[k + 1] = cum[k] + a[k];
    if (cum[ns] <= 0) return -1;
    for (int k = 0; k < ns; ++k) cum[k] = cum[k] / cum[ns];
    cum[ns]     = 1;
    const int j = hunt(cum, ns + 1, rng.uniform());
    return j < 1 || j > ns ? -1 : j - 1;
}

// The scattering species, by the scattering opacities as; with isotropic
// scattering the number Fortran draws anyway
template <class Rng>
RADMC_HD int scat_species(const Mono &m, Rng &rng, const double *as) {
    if (m.scatmode > 1) return pick_species(rng, as, m.nspec());
    rng.uniform();
    return 0;
}

// An unpolarized photon along dir (the photpkg of scattering_mode 5)
RADMC_HD bool unpolarized(Stokes &st, const double dir[3]) {
    st.q = 0, st.u = 0, st.v = 0;
    return make_s_vector(dir, st.s);
}

// The direction after scattering by species s at frequency inu, as
// walk_full_path_*, of a photon with energy e and (mode 5) Stokes state
// st; false where Fortran stops
template <class Rng>
RADMC_HD bool scat_dir(const Mono &m,
    Rng                           &rng,
    int                            inu,
    int                            s,
    double                         dir[3],
    double                         e,
    Stokes                        &st) {
    if (m.scatmode <= 1) {
        random_dir(rng, dir);
        return true;
    }
    if (m.scatmode >= 5) return pol_scatter(m.pol, rng, inu, s, e, st, dir);
    double d[3];
    if (m.scatmode == 2) hg_random_dir(rng, m.kappa_g(inu, s), d);
    else if (!m.pol.t.random_dir(rng, inu, s, d)) return false;
    rotate_vec(d, dir);
    for (int e = 0; e < 3; ++e) dir[e] = d[e];
    return true;
}

// The photon's next cell crossing, on m's kind of grid
RADMC_HD RayStep next_crossing(const Mono &m, RayState &r) {
    if (m.grid.coord >= 100)
        return m.has_tree
                   ? next_crossing_spher(m.tree, m.faces, r, 1e99, m.spheres)
                   : next_crossing_spher(m.grid, m.faces, r, 1e99, m.spheres);
    return m.has_tree ? next_crossing_cart(m.tree, r, 1e99, m.spheres)
                      : next_crossing_cart(m.grid, r, 1e99, m.spheres);
}

// Bounds of cell c, in grid coordinates
RADMC_HD void cell_bounds(const Mono &m, int c, double lo[3], double hi[3]) {
    if (m.has_tree) m.tree.bounds(m.tree.node[c], lo, hi);
    else RegularNodes{m.grid}.bounds(c, lo, hi);
}

// The cell containing the Cartesian point x, or -1 (amr_findcell)
RADMC_HD int locate(const Mono &m, const double x[3]) {
    return m.has_tree ? m.tree.locate(x[0], x[1], x[2])
                      : m.grid.locate(x[0], x[1], x[2]);
}

// A cell by the cumulative table cum (ncells + 1), and a random position x
// in it (montecarlo_random_pos_in_cell)
template <class Rng>
RADMC_HD int cell_source(const Mono &m,
    Rng                             &rng,
    const TableView<double>         &cum,
    double                           x[3]) {
    const int icell = hunt(cum.a, int(cum.n0), rng.uniform());
    const int c     = m.cellindex(icell - 1) - 1;
    double    lo[3], hi[3];
    cell_bounds(m, c, lo, hi);
    random_pos_in_cell(rng, m.grid.coord, lo, hi, x);
    return c;
}

// The driver's photon energies and source shares, as
// do_monte_carlo_scattering (at one frequency) or _bjorkmanwood, from the
// luminosities star_lum, starlumtot and src, by pick_source: mc_thermemistot
// (monochromatic) or heatsourcelumtot (thermal), emisquanttot, extlumtot,
// stellarsrclumtot, mc_bc_lumall. lumcum (nstars + 1) is built here: equal
// shares per star with weighted photons, as Fortran; else cumulative by
// luminosity (Fortran's star_lumcum is not cumulative). Without stars the
// illumination beams take their place (fluxes illum_fluxtot, in starlum),
// as Fortran: energies without the mirror factor, and cumulative fluxes
// over starlum.
inline void mono_setup(Mono &m,
    const double            *lum,
    double                   starlum,
    const double            *src,
    long long                nphot,
    double                  *lumcum,
    double                  *estar) {
    const bool   ill  = m.stars.nill() > 0;
    const int    n    = ill ? m.stars.nill() : m.stars.n();
    const double fact = m.mirror ? 0.5 : 1;
    if (ill) lum = m.stars.ill_flux.a;
    int nst = 0;
    for (int i = 0; i < n; ++i) nst += lum[i] > 0;
    lumcum[0] = 0;
    if (m.weighted) {
        int nsrc = nst;
        for (int k = 0; k < 5; ++k) nsrc += src[k] > 0;
        for (int k = 0; k < 5; ++k) m.esrc[k] = fact * src[k] * nsrc / nphot;
        for (int i = 0; i < n; ++i)
            estar[i] = ill ? lum[i] * nsrc / nphot
                           : m.stars.fraclum(i) * fact * lum[i] * nsrc / nphot;
        for (int k = 0; k < 5; ++k)
            m.cumlum[k] =
                (k > 0 ? m.cumlum[k - 1] : 0) + (src[k] > 0 ? 1.0 / nsrc : 0);
        for (int i = 0; i < n; ++i)
            lumcum[i + 1] = lumcum[i] + (lum[i] > 0 ? 1.0 / nst : 0);
    } else {
        m.eall = (src[0] + src[3] + src[1] + starlum + src[2] + src[4]) /
                 nphot * fact;
        const double inv =
            1 / (src[0] + src[1] + src[2] + src[3] + src[4] + starlum);
        double c = 0;
        for (int k = 0; k < 5; ++k) {
            c           = c + src[k];
            m.cumlum[k] = c * inv;
        }
        c = 0;
        for (int i = 0; i < n; ++i)
            c             = c + lum[i],
            lumcum[i + 1] = ill ? c / starlum : lumcum[i] + lum[i] / starlum;
    }
    if (n > 0) lumcum[n] = 1;
    m.stars.lumcum = {lumcum, std::size_t(n) + 1, 1};
    m.estar        = {estar, std::size_t(n), 1};
}

// The mean-intensity tally of a cell, from a segment's length times its
// mean energy: float as Fortran (each segment divided by 4 pi V), or fixed
// (q != nullptr, tests): integer units of unit, divided at the end, so
// sums are the same in any order (any number of threads or GPUs).
struct Tally {
    double        *f    = nullptr;
    std::uint64_t *q    = nullptr;
    double         unit = 0;
    std::size_t    n    = 0; // cells: polarized sources f[c + n * stokes]
    RADMC_HD void  add(int c, double el, double vol, double w = 1) const {
        if (q) atomic_add(&q[c], std::uint64_t(el * w / unit + 0.5));
        else atomic_add(&f[c], el / (vol * 12.566371) * w);
    }
};

struct MonoPhoton {
    RayState r;
    double   ener, ener0, taupath, tau;
    double   mu; // cosine towards m.obs when the path began (scatsrc)
    int      nscat;
    Stokes   st; // scattering_mode 5 (E = ener)
};

// The cosine towards the observer, at the start of walk_cells_scat
RADMC_HD double obs_mu(const Mono &m, const double d[3]) {
    return d[0] * m.obs[0] + d[1] * m.obs[1] + d[2] * m.obs[2];
}

// Launch (walk_full_path_scat up to its scattering loop); false where
// Fortran stops
template <class Rng>
RADMC_HD bool mono_emit(const Mono &m, Rng &rng, MonoPhoton &p) {
    const int k = pick_source(rng, m.cumlum);
    p.ener0     = m.weighted ? m.esrc[k < 5 ? k : 0] : m.eall;
    if (k == 5) {
        Launch l;
        if (!(m.stars.n() > 0 ? emit_star(rng, m.stars, m.mirror, m.weighted, l)
                              : emit_illum(rng, m.stars, m.grid, l)))
            return false;
        for (int e = 0; e < 3; ++e) p.r.pos[e] = l.x[e], p.r.dir[e] = l.d[e];
        p.r.cell = l.cell;
        if (m.weighted) p.ener0 = m.estar(l.star);
    } else if (k == 4) {
        int idir, ilr;
        if (!emit_bc(rng,
                m.src,
                m.grid.xi,
                m.grid.n,
                m.grid.coord,
                p.r.pos,
                p.r.dir,
                idir,
                ilr))
            return !fail(m);
        p.r.cell = locate(m, p.r.pos);
    } else if (k == 3) {
        const int c = cell_source(m, rng, m.src.ssrc_cum, p.r.pos);
        p.r.cell    = c;
        random_dir(rng, p.r.dir);
        if (m.src.ssrc_dens.n0 > 1) rng.uniform(); // the template: unused
    } else if (k == 2) {
        emit_extlum(rng, m.stars.contsph, m.mirror, p.r.pos, p.r.dir);
        p.r.cell = -1;
    } else if (k == 1) return !fail(m); // quantum: never
    else {
        const int c = cell_source(m, rng, m.thermcum, p.r.pos);
        p.r.cell    = c;
        if (m.aligned) { // montecarlo_aligned_randomphot
            double a[mc_max_species];
            for (int k = 0; k < m.nspec(); ++k)
                a[k] = m.rho(c, k) * m.kappa_a(m.inu, k);
            const int    sp   = pick_species(rng, a, m.nspec());
            const double d[3] = {m.aligndir(c, 0),
                m.aligndir(c, 1),
                m.aligndir(c, 2)};
            if (sp < 0 || !aligned_emission(m.align,
                              rng,
                              m.inu,
                              sp,
                              d,
                              m.aligneff(c, 0),
                              p.r.dir,
                              p.st))
                return !fail(m);
            p.st.q = p.ener0 * p.st.q, p.st.u = p.ener0 * p.st.u;
            p.st.v = p.ener0 * p.st.v;
        } else random_dir(rng, p.r.dir);
    }
    if (m.scatmode >= 5 && !(m.aligned && k == 0) &&
        !unpolarized(p.st, p.r.dir))
        return !fail(m);
    p.ener    = p.ener0;
    p.nscat   = 0;
    p.mu      = obs_mu(m, p.r.dir);
    p.tau     = 0;
    p.taupath = -std::log(1 - rng.uniform());
    return true;
}

// One cell crossing of walk_cells_scat, and the scattering event of
// walk_full_path_scat if there is one; true when the photon is done.
// t gets the mean-intensity tally.
template <class Rng>
RADMC_HD bool
mono_event(const Mono &m, Rng &rng, MonoPhoton &p, const Tally &t) {
    const double  prev[3]  = {p.r.pos[0], p.r.pos[1], p.r.pos[2]};
    const double  prevdirz = p.r.dir[2];
    const int     c        = p.r.cell;
    const RayStep s        = next_crossing(m, p.r);
    if (s.nudges > max_corner_nudges) return true; // stuck in a corner
    const bool destroyed = s.sphere < 0;           // hit a star
    // Out of the grid for good: outside before and after the step, not
    // stopped at a sphere it passed through (a ray leaving a spherical grid
    // inwards crosses its hole and comes back)
    bool       arrived = destroyed || (c < 0 && p.r.cell < 0 && s.sphere == 0);
    const double dx = p.r.pos[0] - prev[0], dy = p.r.pos[1] - prev[1],
                 dz = p.r.pos[2] - prev[2];
    const double ds = std::sqrt(dx * dx + dy * dy + dz * dz);
    double       aa = 0, as = 0, dtau = 0, asp[mc_max_species], w = 1;
    if (c >= 0) {
        for (int k = 0; k < m.nspec(); ++k) {
            asp[k] = m.rho(c, k) * m.kappa_s(m.inu, k) + 1e-99;
            aa     = aa + (m.rho(c, k) * m.kappa_a(m.inu, k) + 1e-99);
            as     = as + asp[k];
        }
        dtau = as * ds;
        if (m.scatsrc && (m.scatmode == 2 || m.scatmode == 3)) { // phase mix
            w = 0;
            for (int k = 0; k < m.nspec(); ++k) {
                const double pf = m.scatmode == 2
                                      ? hg_phasefunc(m.kappa_g(m.inu, k), p.mu)
                                      : m.pol.t.phasefunc(m.inu, k, p.mu);
                if (pf < 0) return fail(m);
                w = w + pf * asp[k] / as;
            }
        }
    }
    // Absorbed continuously: the segment's mean energy is tallied, times
    // its length (meanint) or scattering optical depth (scatsrc); polarized
    // sources (modes 4, 5) per species and Stokes component
    bool bad    = false;
    auto absorb = [&](double dtauscat, double dl) {
        const double dtauabs = dtauscat * aa / as, xp = std::exp(-dtauabs);
        const double xx =
            dtauabs > 1e-6 ? (1 - xp) / dtauabs : 1 - 0.5 * dtauabs;
        const double enerav = p.ener * xx;
        if (p.nscat + 1 < m.sel[0] || p.nscat + 1 > m.sel[1]) {
            // not selected (selectscat): no tally, no checks
        } else if (m.scatsrc && m.scatmode >= 4) {
            Stokes st = p.st; // mode 5: averaged over the segment
            if (m.scatmode == 4) bad = !unpolarized(st, p.r.dir);
            else st.q = st.q * xx, st.u = st.u * xx, st.v = st.v * xx;
            // 2-D axisymmetric (dust_2daniso): n, s turned so that the event
            // lies at azimuth 0, then by 2 pi / nphi for each further azimuth
            double n[3] = {p.r.dir[0], p.r.dir[1], p.r.dir[2]}, cd = 1, sd = 0;
            if (m.nphi > 0) {
                const double x = p.r.pos[0], y = p.r.pos[1];
                const double l = std::sqrt(x * x + y * y);
                if (l > 0) rotate_z(n, st.s, x / l, -(y / l));
                cd = std::cos(6.28318530717958647692528676656 / m.nphi);
                sd = std::sin(6.28318530717958647692528676656 / m.nphi);
            }
            int jmu = 0; // the mu bracket of the last azimuth
            for (int d = 0; d <= m.nphi && !bad; ++d) {
                for (int k = 0; k < m.nspec() && !bad; ++k) {
                    double src[4];
                    bad = !pol_scatsource(m.pol.t,
                        m.inu,
                        k,
                        enerav,
                        st,
                        n,
                        m.obs,
                        m.sobs,
                        src,
                        &jmu);
                    for (int i = 0; i < 4 && !bad; ++i)
                        atomic_add(&t.f[c + t.n * (i + 4 * d)],
                            m.rho(c, k) * src[i] * dl / m.vol(c));
                }
                if (m.nphi > 0) rotate_z(n, st.s, cd, sd);
            }
        } else t.add(c, (m.scatsrc ? dtauscat : dl) * enerav, m.vol(c), w);
        p.ener = p.ener * xp;
        if (m.scatmode >= 5)
            p.st.q = p.st.q * xp, p.st.u = p.st.u * xp, p.st.v = p.st.v * xp;
    };
    if (p.tau + dtau >= p.taupath) {
        // Scattering in this cell
        const double dtauscat = p.taupath - p.tau;
        absorb(dtauscat, dtauscat / as);
        if (bad) return fail(m);
        const double fr = (p.taupath - p.tau) / dtau;
        for (int e = 0; e < 3; ++e)
            p.r.pos[e] = prev[e] + fr * (p.r.pos[e] - prev[e]);
        p.r.dir[2]   = prevdirz;
        p.r.cell     = c;
        const int sp = scat_species(m, rng, asp);
        if (sp < 0) return fail(m);
        if (p.ener <= m.rellimit * p.ener0 || destroyed) return true;
        if (++p.nscat == m.maxscat) return true;
        if (!scat_dir(m, rng, m.inu, sp, p.r.dir, p.ener, p.st)) return fail(m);
        p.mu      = obs_mu(m, p.r.dir);
        p.tau     = 0;
        p.taupath = -std::log(1 - rng.uniform());
        return false;
    }
    if (c >= 0) {
        absorb(dtau, ds);
        if (bad) return fail(m);
        if (p.ener <= m.rellimit * p.ener0) arrived = true;
    }
    p.tau = p.tau + dtau;
    return arrived;
}

// Photon id's random numbers in production: its own Philox stream,
// numbered from base (one range per frequency)
struct PhiloxIds {
    std::uint32_t      seed;
    std::uint64_t      base;
    RADMC_HD PhotonRng operator()(std::uint64_t id) const {
        return {seed, base + id};
    }
};

template <class Rng, class Photon> struct Slot {
    Photon p;
    Rng    rng;
    bool   busy;
};

// The persistent-slot driver: nslots photons in flight, each slot taking
// the next photon id when its photon is done, kmax events per launch.
// make_rng(id) gives photon id's random numbers; the kernel k has
// k.emit(rng, p, id) (false where Fortran stops) and k.event(rng, p) (true
// when the photon is done). Prints "Photon nr" at each countwrite-th
// photon launched (> 0, as Fortran without OpenMP). Returns the photons not
// launched.
template <class Exec, class Rng, class Kernel, class MakeRng>
long long run_photons(Exec ex,
    const Kernel          &k,
    long long              nphot,
    MakeRng                make_rng,
    std::size_t            nslots,
    int                    kmax,
    long long              countwrite = 0) {
    long long shown = 0;
    using S         = Slot<Rng, typename Kernel::Photon>;
    Buffer<S, Exec::space>             slot(nslots);
    Buffer<std::uint64_t, Exec::space> count(2); // next id, stops
    Buffer<std::uint64_t>              c(2);
    c.data()[0] = c.data()[1] = 0;
    deep_copy(count, c);
    S             *sl = slot.data();
    std::uint64_t *ct = count.data();
    launch(ex, nslots, RADMC_LAMBDA(std::size_t i) { sl[i].busy = false; });
    for (;;) {
        launch(
            ex,
            nslots,
            RADMC_LAMBDA(std::size_t i) {
                S &s = sl[i];
                for (int e = 0; e < kmax; ++e) {
                    if (!s.busy) {
                        const std::uint64_t id = atomic_fetch_add(&ct[0], 1);
                        if (id >= std::uint64_t(nphot)) return;
                        s.rng  = make_rng(id);
                        s.busy = k.emit(s.rng, s.p, id);
                        if (!s.busy) atomic_add(&ct[1], std::uint64_t(1));
                        continue;
                    }
                    if (k.event(s.rng, s.p)) s.busy = false;
                }
            });
        const double busy = reduce_sum(
            ex,
            nslots,
            RADMC_LAMBDA(std::size_t i) { return double(sl[i].busy); });
        deep_copy(c, count);
        const long long started = std::min((long long)c.data()[0], nphot);
        for (; countwrite > 0 && shown + countwrite <= started;
            shown += countwrite)
            std::printf(" Photon nr %12lld\n", shown + countwrite);
        if (countwrite > 0) std::fflush(stdout);
        if (busy == 0 && c.data()[0] >= std::uint64_t(nphot))
            return c.data()[1];
    }
}

struct MonoKernel {
    using Photon = MonoPhoton;
    Mono  m;
    Tally t;
    template <class Rng>
    RADMC_HD bool emit(Rng &rng, Photon &p, std::uint64_t) const {
        return mono_emit(m, rng, p);
    }
    template <class Rng> RADMC_HD bool event(Rng &rng, Photon &p) const {
        const bool done = mono_event(m, rng, p, t);
        if (done && m.events) // the last scattering may draw no direction
            atomic_add(m.events,
                std::uint64_t(p.nscat - (p.nscat == m.maxscat)));
        return done;
    }
};

// The monochromatic Monte Carlo at m's frequency, tallied in t
template <class Exec, class Rng, class MakeRng>
long long mono_run(Exec ex,
    const Mono         &m,
    long long           nphot,
    MakeRng             make_rng,
    const Tally        &t,
    std::size_t         nslots,
    int                 kmax,
    long long           countwrite = 0) {
    return run_photons<Exec, Rng>(ex,
        MonoKernel{m, t},
        nphot,
        make_rng,
        nslots,
        kmax,
        countwrite);
}

} // namespace radmc
