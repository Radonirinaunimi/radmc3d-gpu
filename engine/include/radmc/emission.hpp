// Dust temperature from absorbed energy, and the frequency of re-emitted
// photons, by the tables of make_emiss_dbase (montecarlo_module): what the
// thermal Monte Carlo uses at each absorption event and at the end.
#pragma once

#include <cmath>
#include <radmc/hunt.hpp>
#include <radmc/table.hpp>

namespace radmc {

struct EmissionDb {
    TableView<double> temp;        // db_temp(ntemp)
    TableView<double> enertemp;    // db_enertemp(ntemp, nspec)
    TableView<double> logenertemp; // db_logenertemp(ntemp, nspec)
    TableView<double> cumulnorm;   // db_cumulnorm(nfreq + 1, ntemp * nspec)

    // compute_dusttemp_energy_bd: temperature of species s that emits
    // ener; -1 above the table, where Fortran stops
    RADMC_HD double   temp_energy(double ener, int s) const {
        const int n = temp.n0;
        const int i = hunt(&logenertemp(0, s), n, std::log(ener));
        if (i >= n) return -1;
        if (i <= 0) {
            double eps = ener / enertemp(0, s);
            return eps * temp(0);
        }
        double eps =
            (ener - enertemp(i - 1, s)) / (enertemp(i, s) - enertemp(i - 1, s));
        return (1 - eps) * temp(i - 1) + eps * temp(i);
    }

    // compute_dusttemp_coupled_bd: common temperature of all species, of
    // densities rho, that emit entotal in volume vol; -1 above the table
    RADMC_HD double
    temp_coupled(const double *rho, double entotal, double vol) const {
        const int    n = temp.n0, nspec = enertemp.n1;
        const double x  = entotal / vol;
        auto         en = [&](int i) { // emission at temp(i), as hunt_temp
            double e = 0;
            for (int s = 0; s < nspec; ++s) e = e + rho[s] * enertemp(i, s);
            return e;
        };
        int lo = 0, hi = n + 1; // hunt_temp, without its starting guess
        while (hi - lo > 1) {
            int m = (hi + lo) / 2;
            if (x > en(m - 1)) lo = m;
            else hi = m;
        }
        if (lo >= n) return -1;
        if (lo <= 0) {
            double eps = x / en(0);
            return eps * temp(0);
        }
        double e1 = en(lo - 1), e2 = en(lo);
        double eps = (x - e1) / (e2 - e1);
        return (1 - eps) * temp(lo - 1) + eps * temp(lo);
    }

    // The species (0-based) emitting by its energy enerpart(k) (enercum
    // of pick_randomfreq_db, summed as Fortran); -1 where Fortran stops
    template <class Rng, class E>
    RADMC_HD int pick_spec(Rng &rng, const E &enerpart) const {
        const int nspec = enertemp.n1;
        if (nspec <= 1) return 0;
        auto cum = [&](int i) {
            double c = 0;
            for (int k = 0; k < i; ++k) c = c + enerpart(k);
            return c;
        };
        const double rn = rng.uniform() * cum(nspec);
        const int    s  = hunt_by(nspec + 1, cum, rn) - 1;
        return s < 0 || s >= nspec ? -1 : s;
    }

    // pick_randomfreq_db: the frequency (0-based) of a photon emitted by
    // species s at temperature ts; interpolate = iranfreqmode 1. -1 where
    // Fortran stops.
    template <class Rng>
    RADMC_HD int pick_freq(Rng &rng, int s, double ts, bool interpolate) const {
        const int nt = temp.n0, nf = cumulnorm.n0 - 1;
        int       it  = hunt(&temp(0), nt, ts); // 1-based
        double    eps = 0;
        if (it >= nt) return -1; // above the table
        if (it <= 0) it = 1;
        else {
            eps = (ts - temp(it - 1)) / (temp(it) - temp(it - 1));
            if (eps > 1 || eps < 0) return -1;
        }
        int inu;
        if (interpolate) { // db_cumul, computed where hunt looks
            const double *c1 = &cumulnorm(0, it - 1 + nt * s),
                         *c2 = c1 + nf + 1;
            auto cum = [&](int i) { return (1 - eps) * c1[i] + eps * c2[i]; };
            if (std::fabs(cum(nf) - 1) > 1e-11) return -1;
            const double rn = rng.uniform();
            inu             = hunt_by(nf, cum, rn);
            if (inu < 1 || inu > nf) return -1;
        } else {
            if (eps > 0.5 && it < nt - 1) it = it + 1;
            const double rn = rng.uniform();
            inu             = hunt(&cumulnorm(0, it - 1 + nt * s), nf, rn);
        }
        return inu - 1;
    }
};

} // namespace radmc
