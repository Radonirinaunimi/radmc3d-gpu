// Level populations of the line species (lines_module, sources_module's
// lines_compute_and_store_local_populations), per cell.
#pragma once

#include <cmath>
#include <complex>
#include <radmc/field.hpp>
#include <radmc/hunt.hpp>
#include <radmc/launch.hpp>
#include <radmc/table.hpp>

namespace radmc {

// Complex arithmetic as gfortran does it (-fcx-fortran-rules): products
// without NaN recovery, quotients by Smith's range reduction, a real
// operand without its zero imaginary part
struct Cplx {
    double re, im;
};
RADMC_HD Cplx operator*(Cplx a, Cplx b) {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
RADMC_HD Cplx operator*(Cplx a, double r) { return {a.re * r, a.im * r}; }
RADMC_HD Cplx operator+(double r, Cplx a) { return {r + a.re, a.im}; }
RADMC_HD Cplx operator-(double r, Cplx a) { return {r - a.re, -a.im}; }
RADMC_HD Cplx operator/(Cplx a, Cplx b) {
    if (std::fabs(b.re) < std::fabs(b.im)) {
        const double t = b.re / b.im, d = b.re * t + b.im;
        return {(a.re * t + a.im) / d, (a.im * t - a.re) / d};
    }
    const double t = b.im / b.re, d = b.im * t + b.re;
    return {(a.im * t + a.re) / d, (a.im - a.re * t) / d};
}
RADMC_HD Cplx cexp(Cplx a) { // libm's cexp: exp(re) (cos im, sin im)
#if defined(__CUDA_ARCH__)
    const double e = std::exp(a.re);
    return {e * std::cos(a.im), e * std::sin(a.im)};
#else
    const std::complex<double> z = std::exp(std::complex<double>(a.re, a.im));
    return {z.real(), z.imag()};
#endif
}

// voigt_humlicek of lines_module (Humlicek 1982). Its constants are
// single precision (REAL literals), and so is its argument: cmplx(y,-x)
// has no KIND.
RADMC_HD double voigt_humlicek(double x, double y) {
    if (y == 0) return std::exp(-(x * x));
    auto       f  = [](float v) { return double(v); };
    const Cplx t  = {f(float(y)), f(float(-x))};
    auto       a1 = [&](Cplx t) { return t * f(.5641896f) / (.5 + t * t); };
    auto       a2 = [&](Cplx t, Cplx u) {
        return t * (f(1.410474f) + u * f(.5641896f)) / (.75 + u * (3. + u));
    };
    auto a3 = [&](Cplx t) {
        return (f(16.4955f) +
                   t * (f(20.20933f) +
                           t * (f(11.96482f) +
                                   t * (f(3.778987f) + t * f(0.5642236f))))) /
               (f(16.4955f) +
                   t * (f(38.82363f) +
                           t * (f(39.27121f) +
                                   t * (f(21.69274f) +
                                           t * (f(6.699398f) + t)))));
    };
    auto a4 = [&](Cplx t, Cplx u) {
        return t *
               (f(36183.31f) -
                   u * (f(3321.99f) -
                           u * (f(1540.787f) -
                                   u * (f(219.031f) -
                                           u * (f(35.7668f) -
                                                   u * (f(1.320522f) -
                                                           u * f(.56419f))))))) /
               (f(32066.6f) -
                   u * (f(24322.8f) -
                           u * (f(9022.23f) -
                                   u * (f(2186.18f) -
                                           u * (f(364.219f) -
                                                   u * (f(61.5704f) -
                                                           u * (f(1.84144f) -
                                                                   u)))))));
    };
    const double s = std::fabs(x) + y;
    Cplx         z;
    if (y > 15) z = a1(t);
    else if (y >= 5.5) z = s >= 15 ? a1(t) : a2(t, t * t);
    else if (y > 0.75) z = s >= 15 ? a1(t) : s < 5.5 ? a3(t) : a2(t, t * t);
    else if (s >= 15) z = a1(t);
    else if (s >= 5.5) z = a2(t, t * t);
    else if (y >= 0.195 * std::fabs(x) - 0.176) z = a3(t);
    else {
        const Cplx u = t * t, e = cexp(u), w = a4(t, u);
        z = {e.re - w.re, e.im - w.im};
    }
    return z.re;
}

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
