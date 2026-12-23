// The thermal Monte Carlo of Bjorkman & Wood: do_monte_carlo_bjorkmanwood,
// walk_full_path_bjorkmanwood, walk_cells_thermal and do_absorption_event
// of montecarlo_module, with the same arithmetic and order of random
// numbers. Sources: stars; the scattering of mono.hpp; temperatures from the
// cell's absorbed energy at each event (ifast = 0), per species
// (itempdecoup = 1) or common (coupled); the grids of mono.hpp.
#pragma once

#include <radmc/emission.hpp>
#include <radmc/mono.hpp>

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
};

struct ThermalPhoton {
    RayState r;
    double   energy, taupath, tau;
    int      inu;
    Stokes   st; // scattering_mode 5 (E = energy)
};

// The photon's next path, in optical depth (the start of
// walk_cells_thermal's caller loop)
template <class Rng> RADMC_HD void new_path(Rng &rng, ThermalPhoton &p) {
    p.taupath = -std::log(1 - rng.uniform());
    p.tau     = 0;
}

// Launch from a star; false where Fortran stops
template <class Rng>
RADMC_HD bool thermal_emit(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono &m = t.m;
    Launch      l;
    if (!emit_star(rng, m.stars, m.mirror, m.weighted, l)) return false;
    for (int e = 0; e < 3; ++e) p.r.pos[e] = l.x[e], p.r.dir[e] = l.d[e];
    p.r.cell = l.cell;
    p.energy = m.weighted ? m.estar(l.star) : m.eall;
    p.inu    = star_freq(rng, m.stars, l.star);
    if (m.scatmode >= 5 && !unpolarized(p.st, p.r.dir)) return !fail(m);
    new_path(rng, p);
    return true;
}

// do_absorption_event: the cell's temperatures from its absorbed energy,
// and the frequency of the re-emitted photon; false above the table
template <class Rng>
RADMC_HD bool absorption_event(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono &m = t.m;
    const int   c = p.r.cell, ns = m.nspec();
    double      part[mc_max_species], temp[mc_max_species];
    if (ns == 1) part[0] = p.energy;
    else {
        double a = 0;
        for (int k = 0; k < ns; ++k) {
            part[k] = m.rho(c, k) * m.kappa_a(p.inu, k);
            a       = a + part[k];
        }
        for (int k = 0; k < ns; ++k) part[k] = p.energy * part[k] / a;
    }
    if (t.coupled) {
        double e = 0;
        for (int k = 0; k < ns; ++k) e = e + atomic_read(&t.cumen[k + ns * c]);
        temp[0] = t.db.temp_coupled(&m.rho(c, 0), e, m.vol(c));
        for (int k = 1; k < ns; ++k) temp[k] = temp[0];
    } else
        for (int k = 0; k < ns; ++k) {
            const double e =
                atomic_read(&t.cumen[k + ns * c]) / (m.rho(c, k) * m.vol(c));
            temp[k] = t.db.temp_energy(e, k);
        }
    for (int k = 0; k < ns; ++k)
        if (temp[k] < 0) return false;
    p.inu = t.db.pick_freq(rng, temp, part, t.interpolate);
    return p.inu >= 0;
}

// One cell crossing of walk_cells_thermal, and the absorption or
// scattering event of walk_full_path_bjorkmanwood if there is one; true
// when the photon is done
template <class Rng>
RADMC_HD bool thermal_event(const Thermal &t, Rng &rng, ThermalPhoton &p) {
    const Mono   &m        = t.m;
    const double  prev[3]  = {p.r.pos[0], p.r.pos[1], p.r.pos[2]};
    const double  prevdirz = p.r.dir[2];
    const int     c = p.r.cell, ns = m.nspec();
    const RayStep s = next_crossing(m, p.r);
    if (s.nudges > max_corner_nudges) return true; // stuck in a corner
    const bool   destroyed = s.sphere < 0;         // hit a star
    const double dx = p.r.pos[0] - prev[0], dy = p.r.pos[1] - prev[1],
                 dz = p.r.pos[2] - prev[2];
    const double ds = std::sqrt(dx * dx + dy * dy + dz * dz);
    double       aa[mc_max_species], as[mc_max_species], aat = 0, ast = 0;
    double       albedo = 0, dtau = 0;
    if (c >= 0) {
        for (int k = 0; k < ns; ++k) {
            aa[k] = m.rho(c, k) * m.kappa_a(p.inu, k);
            as[k] = m.rho(c, k) * m.kappa_s(p.inu, k);
            aat   = aat + aa[k];
            ast   = ast + as[k];
        }
        const double at = aat + ast;
        albedo          = ast / at;
        dtau            = at * ds;
    }
    const double absorb  = 1 - albedo;
    auto         deposit = [&](double dum) {
        for (int k = 0; k < ns; ++k)
            atomic_add(&t.cumen[k + ns * c], dum * aa[k]);
    };
    if (p.tau + dtau >= p.taupath) {
        // An event in this cell (a star behind it is not reached)
        const double fr = (p.taupath - p.tau) / dtau;
        deposit(absorb * (p.taupath - p.tau) * p.energy / aat);
        for (int e = 0; e < 3; ++e)
            p.r.pos[e] = prev[e] + fr * (p.r.pos[e] - prev[e]);
        p.r.dir[2] = prevdirz;
        p.r.cell   = c;
        if (rng.uniform() >= albedo) {
            if (!absorption_event(t, rng, p)) return fail(m);
            random_dir(rng, p.r.dir);
            if (m.scatmode >= 5 && !unpolarized(p.st, p.r.dir)) return fail(m);
        } else {
            const int sp = scat_species(m, rng, as);
            if (sp < 0 || !scat_dir(m, rng, p.inu, sp, p.r.dir, p.energy, p.st))
                return fail(m);
        }
        new_path(rng, p);
        return false;
    }
    if (c >= 0) deposit(absorb * dtau * p.energy / aat);
    p.tau = p.tau + dtau;
    if (destroyed) return true;
    if (c < 0 && p.r.cell < 0) { // out for good, see mono_event
        atomic_add(&t.spec[p.inu], std::uint64_t(1));
        return true;
    }
    return false;
}

struct ThermalKernel {
    using Photon = ThermalPhoton;
    Thermal                            t;
    template <class Rng> RADMC_HD bool emit(Rng &rng, Photon &p) const {
        return thermal_emit(t, rng, p);
    }
    template <class Rng> RADMC_HD bool event(Rng &rng, Photon &p) const {
        return thermal_event(t, rng, p);
    }
};

} // namespace radmc
