// Dust opacities per species, and their interpolation in frequency as
// find_dust_kappa_interpol (dust_module) does it.
#pragma once

#include <radmc/core.hpp>

namespace radmc {

// j (1-based) with x between xx[j - 1] and xx[j] (0-based storage), xx
// ascending or descending; 0 or n outside. Numerical Recipes' hunt
// (mathroutines_module) without its starting guess.
RADMC_HD int hunt(const double *xx, int n, double x) {
    bool ascnd = xx[n - 1] > xx[0];
    int  lo = 0, hi = n + 1;
    while (hi - lo > 1) {
        int m = (hi + lo) / 2;
        if ((x > xx[m - 1]) == ascnd) lo = m;
        else hi = m;
    }
    return lo;
}

struct DustOpacity {
    int           nspec = 0, nfreq = 0;
    const double *freq;            // freq_nu, the global frequency grid
    const double *kabs, *ksca, *g; // dust_kappa_abs(inu, ispec) etc.
    // The grid of each species' opacity file, where it has one: own0[s]
    // is its start in the concatenated arrays, nown[s] its size (0: none)
    const int    *own0, *nown;
    const double *ofreq, *okabs, *oksca, *og;

    // kappa_abs (abs) + kappa_scat (sca), or g (gfact), of species s at
    // frequency nu; with Fortran's order of operations
    RADMC_HD double
    kappa(double nu, int s, bool abs, bool sca, bool gfact) const {
        double k    = 0;
        // Linear between points i and i + 1 of the tables a, b, c
        auto   lerp = [&](const double *a,
                          const double *b,
                          const double *c,
                          int           i,
                          double        e) {
            if (abs) k = k + (1 - e) * a[i] + e * a[i + 1];
            if (sca) k = k + (1 - e) * b[i] + e * b[i + 1];
            if (gfact) k = (1 - e) * c[i] + e * c[i + 1];
            return k;
        };
        int n = nown[s];
        if (n > 0) {
            const double *f = ofreq + own0[s];
            if ((nu - f[n - 1]) * (nu - f[0]) < 0) {
                int i = hunt(f, n, nu) - 1;
                return lerp(okabs + own0[s],
                    oksca + own0[s],
                    og + own0[s],
                    i,
                    (nu - f[i]) / (f[i + 1] - f[i]));
            }
        }
        // Outside the file's grid: the global grid, falling to zero over
        // a relative margin beyond its ends
        const double margin = 1e-4;
        const int    lo     = freq[nfreq - 1] > freq[0] ? 0 : nfreq - 1;
        const int    hi     = nfreq - 1 - lo;
        int          i      = -1;
        double       e      = 0;
        if (nu <= freq[lo]) {
            if (nu <= (1 - margin) * freq[lo]) return 0;
            e = (nu - (1 - margin) * freq[lo]) / (margin * freq[lo]);
            i = lo;
        }
        if (nu >= freq[hi]) {
            if (nu >= (1 + margin) * freq[hi]) return 0;
            e = ((1 + margin) * freq[hi] - nu) / (margin * freq[hi]);
            i = hi;
        }
        const std::size_t o = std::size_t(nfreq) * s;
        if (i >= 0) {
            e = e < 0 ? 0 : e > 1 ? 1 : e;
            if (abs) k = k + e * kabs[o + i];
            if (sca) k = k + e * ksca[o + i];
            if (gfact) k = e * g[o + i];
            return k;
        }
        i = hunt(freq, nfreq, nu) - 1;
        return lerp(kabs + o,
            ksca + o,
            g + o,
            i,
            (nu - freq[i]) / (freq[i + 1] - freq[i]));
    }
};

} // namespace radmc
