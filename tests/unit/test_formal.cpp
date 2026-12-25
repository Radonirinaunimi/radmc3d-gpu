#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <radmc/formal.hpp>

using namespace radmc;

TEST_CASE("formal_trace through a uniform slab: I0 e^-tau + S (1 - e^-tau)") {
    // 4 x 4 x 4 cells of 1 cm, density 2, kappa_abs 0.3, kappa_scat 0.2
    // (no scattering source: S = B ka / (ka + ks)), 100 K, two frequencies
    double xi[5] = {0, 1, 2, 3, 4}, rho[64], temp[64];
    double nu[2] = {1e12, 3e13}, ka[2] = {0.3, 0.3}, ks[2] = {0.2, 0.2};
    for (int c = 0; c < 64; c++) rho[c] = 2, temp[c] = 100;
    Formal f{
        {0, {4, 4, 4}, {}, {xi, xi, xi}},
        {},
        false,
        nu,
        {rho, 1},
        {temp, 1},
        {ka, 2, 1},
        {ks, 2, 1}
    };
    const double dirs[2][3] = {
        {  1, 0,   0},
        {0.6, 0, 0.8}
    };
    const double lengths[2]   = {4, 3.5 / 0.8}; // in at z = 0.5, out at z = 4
    const double starts[2][3] = {
        {  -1, 0.5,        2.5},
        {-0.6, 2.5, -0.8 + 0.5}
    };
    for (int k = 0; k < 2; k++) {
        double     in[2] = {1e-14, 0};
        const auto dx    = formal_trace(f, starts[k], dirs[k], 1e99, 0, 1, in);
        CHECK(dx == 1);
        for (int i = 0; i < 2; i++) {
            const double tau = 2 * 0.5 * lengths[k], e = std::exp(-tau);
            const double s = bplanck(100, nu[i]) * 0.3 / 0.5;
            CHECK(in[i] == Catch::Approx((i ? 0 : 1e-14) * e + s * (1 - e))
                               .epsilon(1e-12));
        }
    }
    double in[2] = {0, 0}, p[3] = {-1, -1, -1}, u[3] = {-1, 0, 0};
    CHECK(formal_trace(f, p, u, 1e99, 0, 1, in) == 1); // misses: unchanged
    CHECK(in[0] == 0);
}
