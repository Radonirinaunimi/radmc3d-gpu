// Level populations of the line species (lines_module, sources_module's
// lines_compute_and_store_local_populations), per cell.
#pragma once

#include <cmath>
#include <radmc/field.hpp>
#include <radmc/hunt.hpp>
#include <radmc/launch.hpp>
#include <radmc/table.hpp>

namespace radmc {

// bplanck of rtglobal_module
RADMC_HD double bplanck(double temp, double nu) {
    if (temp == 0) return 0;
    const double xx = 4.7989e-11 * nu / temp;
    if (xx > 709.78271) return 0;
    return 1.47455e-47 * nu * nu * nu / (std::exp(xx) - 1) + 1e-290;
}

// The line tables of the Fortran code (RADMC_TABLE_LINE_*, _ITABLE_LINE_*)
struct LineData {
    TableView<double> energy, gdeg, ptemp, pfunc; // (level | itemp, ispec)
    TableView<int>    species, levsub; // (6, nspec), (ilevsub, ispec)
    RADMC_HD int      nspec() const { return int(species.n1); }
    RADMC_HD bool     fullmolec(int s) const { return species(0, s) != 0; }
    RADMC_HD int      nsub(int s) const { return species(3, s); }
    RADMC_HD int      ntemp(int s) const { return species(5, s); }
};

enum : int { PFUNC_OK = 0, PFUNC_BELOW = 1, PFUNC_ABOVE = 2 };

// The partition function of species s at temperature t, linear in its
// table; PFUNC_BELOW: t at or below the table (its first value, Fortran's
// lines_pfunc_outofrange), PFUNC_ABOVE: beyond it (Fortran stops)
RADMC_HD int partition(const LineData &L, int s, double t, double &pf) {
    const int n = L.ntemp(s);
    int       i = hunt(&L.ptemp(0, s), n, t), code = PFUNC_OK;
    double    eps;
    if (i >= n) return PFUNC_ABOVE;
    if (i >= 1)
        eps = (t - L.ptemp(i - 1, s)) / (L.ptemp(i, s) - L.ptemp(i - 1, s));
    else i = 1, eps = 0, code = PFUNC_BELOW;
    pf = (1 - eps) * L.pfunc(i - 1, s) + eps * L.pfunc(i, s);
    return code;
}

// lines_compute_ltepop for the stored levels: pop(ilevsub, ispec) of the
// species with level data, the rest as it was. hc/k is Fortran's single
// precision constant 1.4387519.
RADMC_HD int lte_populations(const LineData &L,
    double                                   t,
    const double                            *ndens, // (ispec)
    double                                  *pop,
    int                                      ldpop) {
    constexpr double hck  = double(1.4387519f);
    int              code = PFUNC_OK;
    for (int s = 0; s < L.nspec(); ++s) {
        if (!L.fullmolec(s)) continue;
        double    pf;
        const int c = partition(L, s, t, pf);
        if (c == PFUNC_ABOVE) return c;
        code           |= c;
        const double d  = ndens[s] / pf;
        for (int k = 0; k < L.nsub(s); ++k) {
            const int    l     = L.levsub(k, s) - 1;
            const double dek   = hck * (L.energy(l, s) - L.energy(0, s));
            pop[k + ldpop * s] = d * std::exp(-dek / t) * L.gdeg(l, s);
        }
    }
    return code;
}

// lte_populations of the n cells, pop(ld, nspec, n); the sum of 1 per cell
// below a partition table and n + 1 per cell beyond one
template <class Exec>
double lte_all(Exec  exec,
    const LineData   L,
    CellView<double> temp,
    CellView<double> ndens,
    double          *pop,
    int              ld,
    std::size_t      n) {
    const std::size_t stride = std::size_t(ld) * L.nspec();
    return reduce_sum(
        exec,
        n,
        RADMC_LAMBDA(std::size_t c) {
            const int k =
                lte_populations(L, temp(c), &ndens(c), pop + stride * c, ld);
            return k == PFUNC_ABOVE ? double(n) + 1 : double(k != 0);
        });
}

} // namespace radmc
