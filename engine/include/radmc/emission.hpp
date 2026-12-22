// Dust temperature from absorbed energy, by the tables of make_emiss_dbase
// (montecarlo_module): what the thermal Monte Carlo uses after each
// absorption event and at the end.
#pragma once

#include <cmath>
#include <radmc/hunt.hpp>
#include <radmc/table.hpp>

namespace radmc {

struct EmissionDb {
    TableView<double> temp;        // db_temp(ntemp)
    TableView<double> enertemp;    // db_enertemp(ntemp, nspec)
    TableView<double> logenertemp; // db_logenertemp(ntemp, nspec)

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
};

} // namespace radmc
