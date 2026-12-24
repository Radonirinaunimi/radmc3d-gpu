// Table search of the Fortran code.
#pragma once

#include <radmc/core.hpp>

namespace radmc {

// j (1-based) with x between xx(j - 1) and xx(j) (0-based), xx ascending
// or descending; 0 or n outside. Numerical Recipes' hunt (mathroutines_
// module) without its starting guess. xx(i) can be computed on the fly.
template <class F> RADMC_HD int hunt_by(int n, const F &xx, double x) {
    bool ascnd = xx(n - 1) > xx(0);
    int  lo = 0, hi = n + 1;
    while (hi - lo > 1) {
        int m = (hi + lo) / 2;
        if ((x > xx(m - 1)) == ascnd) lo = m;
        else hi = m;
    }
    return lo;
}

RADMC_HD int hunt(const double *xx, int n, double x) {
    return hunt_by(n, [xx](int i) { return xx[i]; }, x);
}

// As hunt, trying first the bracket guess and its neighbours (the same
// result: the bracket is unique)
RADMC_HD int hunt(const double *xx, int n, double x, int guess) {
    const bool ascnd = xx[n - 1] > xx[0];
    for (int j = guess - 1; j <= guess + 1; ++j)
        if (j >= 1 && j < n && (x > xx[j - 1]) == ascnd && (x > xx[j]) != ascnd)
            return j;
    return hunt(xx, n, x);
}

} // namespace radmc
