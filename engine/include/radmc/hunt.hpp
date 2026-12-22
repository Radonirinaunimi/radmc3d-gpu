// Table search of the Fortran code.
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

} // namespace radmc
