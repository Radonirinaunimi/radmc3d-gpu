// The thermal Monte Carlo of Bjorkman & Wood: do_monte_carlo_bjorkmanwood,
// walk_full_path_bjorkmanwood, walk_cells_thermal and do_absorption_event
// of montecarlo_module, with the same arithmetic and order of random
// numbers. Sources: stars, heat sources, thermal boundaries, stellar
// sources, the external field; the scattering of mono.hpp; temperatures from
// the cell's absorbed energy at each event (ifast = 0), per species
// (itempdecoup = 1) or common (coupled); the modified random walk of
// mrw.hpp; the grids of mono.hpp.
#pragma once

#include <radmc/emission.hpp>
#include <radmc/mrw.hpp>

namespace radmc {

// The model of the thermal Monte Carlo: m on all frequencies (inu unused;
// energies of mono_setup without thermal emission), and its tallies
struct Thermal {
    Mono           m;
    EmissionDb     db;
    bool           interpolate = false;   // iranfreqmode = 1
    bool           coupled     = false;   // itempdecoup = 0
    double        *cumen       = nullptr; // mc_cumulener(nspec, ncells)
    std::uint64_t *spec        = nullptr; // mc_integerspec(nfreq): escaped
    // debug_write_stats: per cell the last photon in it (1-based id) and
    // the photons through it (mc_ilastphot, mc_iphotcount); null: off
    std::uint64_t *last = nullptr, *visits = nullptr;
    Mrw            mrw{};
};

struct ThermalPhoton {
    RayState      r;
    double        energy, taupath, tau;
    int           inu;
    Stokes        st;   // scattering_mode 5 (E = energy)
    double        n[3]; // its direction (photpkg%n): the modified random
                        // walk turns r.dir only, as Fortran
    int           prev; // the cell at the start of the path (index_prev)
    int           same; // count_samecell
    std::uint64_t id;   // 1-based, as mc_iphotcurr
};

// The photon's next path, in optical depth (the start of
// walk_cells_thermal's caller loop)
template <class Rng> RADMC_HD void new_path(Rng &rng, ThermalPhoton &p) {
    p.prev    = p.r.cell;
    p.taupath = -std::log(1 - rng.uniform());
    p.tau     = 0;
}

template <class Rng>
RADMC_HD bool absorption_event(const Thermal &t, Rng &rng, ThermalPhoton &p);

// Launch, and the frequency, from one of the sources (pick_source); false
// where Fortran stops
template <class Rng>
RADMC_HD bool thermal_emit(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono    &m    = t.m;
    const Sources &sr   = m.src;
    const int      k    = pick_source(rng, m.cumlum);
    auto           freq = [&](const double *cum) { // hunt in cum(nfreq + 1)
        return hunt(cum, int(m.kappa_a.n0) + 1, rng.uniform()) - 1;
    };
    p.energy = m.weighted ? m.esrc[k < 5 ? k : 0] : m.eall;
    p.same   = 0;
    if (k == 5) {
        Launch l;
        if (!(m.stars.n() > 0 ? emit_star(rng, m.stars, m.mirror, m.weighted, l)
                              : emit_illum(rng, m.stars, m.grid, l)))
            return false;
        for (int e = 0; e < 3; ++e) p.r.pos[e] = l.x[e], p.r.dir[e] = l.d[e];
        p.r.cell = l.cell;
        if (m.weighted) p.energy = m.estar(l.star);
        p.inu = star_freq(rng, m.stars, l.star);
    } else if (k == 4) {
        int idir, ilr;
        if (!emit_bc(rng,
                sr,
                m.grid.xi,
                m.grid.n,
                m.grid.coord,
                p.r.pos,
                p.r.dir,
                idir,
                ilr))
            return !fail(m);
        p.r.cell = locate(m, p.r.pos);
        p.inu    = freq(&sr.bc_spec(0, ilr + 2 * idir));
    } else if (k == 3) {
        const int c = cell_source(m, rng, sr.ssrc_cum, p.r.pos);
        p.r.cell    = c;
        random_dir(rng, p.r.dir);
        const int it = pick_template(rng, int(sr.ssrc_dens.n0), [&](int i) {
            return sr.ssrc_dens(i, c) * sr.ssrc_lum(i);
        });
        p.inu        = freq(&sr.ssrc_spec(0, it));
    } else if (k == 2) {
        emit_extlum(rng, m.stars.contsph, m.mirror, p.r.pos, p.r.dir);
        p.r.cell = -1;
        p.inu    = freq(sr.extcum.a);
    } else if (k == 1) return !fail(m); // quantum: never
    else {                              // heat: absorbed where it is made
        const int c = cell_source(m, rng, sr.heatcum, p.r.pos);
        p.r.cell    = c;
        atomic_add(&t.cumen[m.nspec() * c], p.energy);
        p.inu = -1;
        if (!absorption_event(t, rng, p)) return !fail(m);
        random_dir(rng, p.r.dir);
    }
    if (m.scatmode >= 5 && !unpolarized(p.st, p.r.dir)) return !fail(m);
    for (int e = 0; e < 3; ++e) p.n[e] = p.r.dir[e];
    new_path(rng, p);
    return true;
}

// do_absorption_event: the cell's temperatures from its absorbed energy,
// and the frequency of the re-emitted photon; false above the table
template <class Rng>
RADMC_HD bool absorption_event(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono &m = t.m;
    const int   c = p.r.cell, ns = m.nspec();
    double      a = 0; // the species' share of the energy: part(k) / a
    for (int k = 0; k < ns && (p.inu < 0 || ns > 1); ++k)
        a = a + (p.inu < 0 ? m.rho(c, k) : m.rho(c, k) * m.kappa_a(p.inu, k));
    const int s  = t.db.pick_spec(rng, [&](int k) {
        return p.inu < 0 ? p.energy * m.rho(c, k) / a
                         : p.energy * (m.rho(c, k) * m.kappa_a(p.inu, k)) / a;
    });
    double    ts = -1; // its temperature; all checked, as Fortran
    if (t.coupled) {
        double e = 0;
        for (int k = 0; k < ns; ++k) e = e + atomic_read(&t.cumen[k + ns * c]);
        ts = t.db.temp_coupled(&m.rho(c, 0), e, m.vol(c));
        if (ts < 0) return false;
    } else
        for (int k = 0; k < ns; ++k) {
            const double e =
                atomic_read(&t.cumen[k + ns * c]) / (m.rho(c, k) * m.vol(c));
            const double tk = t.db.temp_energy(e, k);
            if (tk < 0) return false;
            if (k == s) ts = tk;
        }
    if (s < 0) return false;
    p.inu = t.db.pick_freq(rng, s, ts, t.interpolate);
    return p.inu >= 0;
}

// The modified random walk after an event in cell c of
// walk_full_path_bjorkmanwood: in a cell visited trigger times in a row,
// or that used it before, and optically thick, the photon walks out by
// diffusion; its energy goes to the cell, shared by the species' Planck
// mean opacities, and it leaves at a frequency of the energy added. false
// where Fortran stops.
template <class Rng>
RADMC_HD bool mrw_event(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono &m = t.m;
    const Mrw  &w = t.mrw;
    const int   c = p.r.cell, ns = m.nspec();
    double     *st = w.state + 3 * c, *cumen = t.cumen + ns * c;
    if (m.spheres.idx.a && m.spheres.idx(c) != 0) return true;
    if (p.same < w.trigger && atomic_read(st + 2) == 0) return true;
    double e = 0, temp = -1, aross;
    for (int k = 0; k < ns; ++k) e = e + atomic_read(&cumen[k]);
    const double e0 = e;
    if (std::fabs(e / (atomic_read(st) + 1e-90) - 1) > w.enthres ||
        atomic_read(st + 1) <= 0) {
        temp = t.db.temp_coupled(&m.rho(c, 0), e, m.vol(c));
        if (temp < 0) return false;
        aross = rossmean(m, w, c, temp);
        atomic_write(st + 1, aross);
        atomic_write(st, e);
    } else aross = atomic_read(st + 1);
    MrwCell b;
    cell_bounds(m, c, b.x0, b.x1);
    b.spher = m.grid.coord >= 100;
    b.idim  = !b.spher || m.faces.edges(13) != 0 ? 3 : 2;
    if (b.spher && m.faces.edges(12) == 0) b.idim = 1;
    double size = 1e99;
    if (!b.spher)
        for (int e = 0; e < 3; ++e)
            size = b.x1[e] - b.x0[e] < size ? b.x1[e] - b.x0[e] : size;
    else {
        const double d[3] = {b.x1[0] - b.x0[0],
            b.x0[0] * (b.x1[1] - b.x0[1]),
            b.x0[0] * std::sin(0.5 * (b.x0[1] + b.x1[1])) *
                (b.x1[2] - b.x0[2])};
        for (int e = 0; e < b.idim; ++e) size = d[e] < size ? d[e] : size;
    }
    if (size <= 0) return false;
    if (!(size * aross > w.tauthres)) return true;
    atomic_write(st + 2, 1);
    if (temp < 0) temp = t.db.temp_coupled(&m.rho(c, 0), e, m.vol(c));
    if (temp < 0) return false;
    const PlanckAbs ap(m, w, c, temp);
    if (!ap.ok) return false;
    double atot = 0;
    for (int k = 0; k < ns; ++k) atot = atot + ap(k);
    const double enthres =
        temp > w.tempthres ? atomic_read(st) * (1 + w.enthres) : 1e99;
    for (int j = 0; j < 2; ++j) {
        const double *x = j == 0 ? b.x0 : b.x1;
        b.st[0][j] = std::sin(x[1]), b.st[1][j] = std::cos(x[1]);
        b.sp[0][j] = std::sin(x[2]), b.sp[1][j] = std::cos(x[2]);
    }
    const int in = in_cell(b, p.r.pos);
    if (in < 0) return false;
    if (in == 0) { // nudge it, find its cell again
        for (int e = 0; e < 3; ++e)
            p.r.pos[e] = p.r.pos[e] + (rng.uniform() - 0.5) * size * 1e-6;
        if (b.spher) return false;
        p.r.cell = locate(m, p.r.pos);
        return true;
    }
    if (!random_walk(b,
            w,
            rng,
            p.r.pos,
            p.r.dir,
            e,
            p.energy,
            enthres,
            atot,
            aross))
        return false;
    temp = t.db.temp_coupled(&m.rho(c, 0), e, m.vol(c));
    if (temp < 0) return false;
    // Each species' energy to its share of e and of what other photons
    // added meanwhile (none in one thread), the emitting species by the
    // energy added to it (as setting mc_cumulener)
    double now = 0;
    for (int k = 0; k < ns; ++k) now = now + atomic_read(&cumen[k]);
    const double et = e + (now - e0);
    auto         de = [&](int k, double cur) {
        const double n = et * ap(k) / atot;
        return n - cur < 0 ? 0 : n - cur;
    };
    double tot = 0, cum = 0;
    for (int k = 0; k < ns; ++k) tot = tot + de(k, atomic_read(&cumen[k]));
    const double x = ns > 1 ? rng.uniform() * tot : 0;
    int          s = ns > 1 ? -1 : 0; // the last with cum(s) < x, as hunt
    for (int k = 0; k < ns; ++k) {
        const double cur = atomic_read(&cumen[k]), n = et * ap(k) / atot;
        if (ns > 1 && cum < x) s = k;
        cum = cum + de(k, cur);
        if (!atomic_cas(&cumen[k], cur, n)) atomic_add(&cumen[k], n - cur);
    }
    if (s < 0) return false;
    p.inu = t.db.pick_freq(rng, s, temp, t.interpolate);
    return p.inu >= 0;
}

// One cell crossing of walk_cells_thermal, and the absorption or
// scattering event of walk_full_path_bjorkmanwood if there is one; true
// when the photon is done
template <class Rng>
RADMC_HD bool thermal_event(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono  &m        = t.m;
    const double prev[3]  = {p.r.pos[0], p.r.pos[1], p.r.pos[2]};
    const double prevdirz = p.r.dir[2];
    const int    c = p.r.cell, ns = m.nspec();
    if (t.visits && c >= 0 && atomic_exchange(&t.last[c], p.id) != p.id)
        atomic_add(&t.visits[c], std::uint64_t(1));
    const RayStep s = next_crossing(m, p.r);
    if (s.nudges > max_corner_nudges) return true; // stuck in a corner
    const bool   destroyed = s.sphere < 0;         // hit a star
    const double dx = p.r.pos[0] - prev[0], dy = p.r.pos[1] - prev[1],
                 dz  = p.r.pos[2] - prev[2];
    const double ds  = std::sqrt(dx * dx + dy * dy + dz * dz);
    auto         aa  = [&](int k) { return m.rho(c, k) * m.kappa_a(p.inu, k); };
    auto         as  = [&](int k) { return m.rho(c, k) * m.kappa_s(p.inu, k); };
    double       aat = 0, ast = 0, albedo = 0, dtau = 0;
    if (c >= 0) {
        for (int k = 0; k < ns; ++k) aat = aat + aa(k), ast = ast + as(k);
        const double at = aat + ast;
        albedo          = ast / at;
        dtau            = at * ds;
    }
    const double absorb  = 1 - albedo;
    auto         deposit = [&](double dum) {
        for (int k = 0; k < ns; ++k)
            atomic_add(&t.cumen[k + ns * c], dum * aa(k));
    };
    if (p.tau + dtau >= p.taupath) {
        // An event in this cell (a star behind it is not reached)
        const double fr = (p.taupath - p.tau) / dtau;
        deposit(absorb * (p.taupath - p.tau) * p.energy / aat);
        for (int e = 0; e < 3; ++e)
            p.r.pos[e] = prev[e] + fr * (p.r.pos[e] - prev[e]);
        p.r.dir[2] = prevdirz;
        p.r.cell   = c;
        p.same     = c == p.prev ? p.same + 1 : 0;
        if (rng.uniform() >= albedo) {
            if (!absorption_event(t, rng, p)) return fail(m);
            random_dir(rng, p.r.dir);
            if (m.scatmode >= 5 && !unpolarized(p.st, p.r.dir)) return fail(m);
            for (int e = 0; e < 3; ++e) p.n[e] = p.r.dir[e];
        } else { // mode 5 from photpkg's direction
            const int sp = scat_species(m, rng, as);
            double   *d  = m.scatmode >= 5 ? p.n : p.r.dir;
            if (sp < 0 || !scat_dir(m, rng, p.inu, sp, d, p.energy, p.st))
                return fail(m);
            for (int e = 0; e < 3; ++e) p.r.dir[e] = d[e];
        }
        if (t.mrw.on && !mrw_event(t, rng, p)) return fail(m);
        new_path(rng, p);
        return false;
    }
    if (c >= 0) deposit(absorb * dtau * p.energy / aat);
    p.tau = p.tau + dtau;
    if (destroyed) return true;
    if (c < 0 && p.r.cell < 0 &&
        s.sphere == 0) { // out for good, see mono_event
        atomic_add(&t.spec[p.inu], std::uint64_t(1));
        return true;
    }
    return false;
}

struct ThermalKernel {
    using Photon = ThermalPhoton;
    Thermal t;
    template <class Rng>
    RADMC_HD bool emit(Rng &rng, Photon &p, std::uint64_t id) const {
        p.id = id + 1;
        return thermal_emit(t, rng, p);
    }
    template <class Rng> RADMC_HD bool event(Rng &rng, Photon &p) const {
        return thermal_event(t, rng, p);
    }
};

} // namespace radmc
