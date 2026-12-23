#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <radmc/philox.hpp>
#include <radmc/polarization.hpp>
#include <vector>

using namespace radmc;

static const double pi = 3.14159265358979323846;

// Rayleigh scattering on a 181-point theta grid, one frequency, one
// species: Z11 = 1 + mu^2, Z12 = mu^2 - 1, Z22 = Z11, Z33 = Z44 = 2 mu,
// Z34 = 0 (times 3 / 16 pi), with its cumulatives as polarization_total_
// scattering_opacity makes them
struct Rayleigh {
    static constexpr int n = 181;
    std::vector<double>  mui, thetai, z, zc, ks, phi;
    PolTable             p;
    Rayleigh() : mui(n), thetai(n), z(6 * n), zc(2 * n), ks(1), phi(3 * 129) {
        const double f = 3 / (16 * pi);
        for (int i = 0; i < n; ++i) {
            thetai[i] = pi * i / (n - 1), mui[i] = std::cos(thetai[i]);
            const double m = mui[i];
            const double v[6] =
                {1 + m * m, m * m - 1, 1 + m * m, 2 * m, 0, 2 * m};
            for (int k = 0; k < 6; ++k) z[i + n * k] = f * v[k];
        }
        for (int k = 0; k < 2; ++k)
            for (int i = 1; i < n; ++i)
                zc[i + n * k] = zc[i - 1 + n * k] +
                                2 * pi * std::fabs(mui[i] - mui[i - 1]) * 0.5 *
                                    (z[i - 1 + n * k] + z[i + n * k]);
        ks[0] = zc[n - 1];
        for (int i = 0; i < 129; ++i) { // polarization_init
            const double a = i < 128 ? i * 2 * pi / 128 : 2 * pi;
            phi[i]         = a;
            phi[i + 129]   = i < 128 ? 0.5 * std::sin(2 * a) : 0;
            phi[i + 258]   = i < 128 ? 0.5 * (1 - std::cos(2 * a)) : 0;
        }
        p = {
            {{mui.data(), n, 1},
             {z.data(), n, 6},
             {zc.data(), n, 2},
             {ks.data(), 1, 1}},
            {thetai.data(), n, 1},
            {phi.data(), 129, 3}
        };
    }
};

TEST_CASE("make_s_vector and rotate_unit_vector") {
    const double n[3] = {0.3, -0.4, std::sqrt(0.75)};
    double       s[3];
    REQUIRE(make_s_vector(n, s));
    CHECK(unit_pair(n, s));
    double       v[3] = {1, 0, 0};
    const double z[3] = {0, 0, 1};
    rotate_unit_vector(v, z, pi / 2); // right-handed: x about z to y
    CHECK(std::fabs(v[0]) < 1e-15);
    CHECK(std::fabs(v[1] - 1) < 1e-15);
}

TEST_CASE("Rayleigh scattering source at 90 degrees: full polarization") {
    Rayleigh     r;
    Stokes       st;
    const double n[3] = {1, 0, 0}, nobs[3] = {0, 0, 1};
    REQUIRE(make_s_vector(n, st.s));
    double       src[4];
    // Q about sobs: perpendicular to the scattering plane (x, z), in it,
    // and at 45 degrees (all of it in U)
    const double sy[3] = {0, 1, 0}, sx[3] = {1, 0, 0};
    const double s45[3] = {std::sqrt(0.5), std::sqrt(0.5), 0};
    REQUIRE(pol_scatsource(r.p.t, 0, 0, 1, st, n, nobs, sy, src));
    const double i = src[0], q = src[1];
    CHECK(i > 0);
    CHECK(std::fabs(std::fabs(q) - i) < 1e-3 * i); // 100% polarized
    CHECK(q < 0); // Z12 < 0: Q about the plane's normal is negative
    CHECK(std::fabs(src[2]) < 1e-12 * i);
    CHECK(src[3] == 0);
    REQUIRE(pol_scatsource(r.p.t, 0, 0, 1, st, n, nobs, sx, src));
    CHECK(std::fabs(src[1] + q) < 1e-12 * i); // the sign flips
    REQUIRE(pol_scatsource(r.p.t, 0, 0, 1, st, n, nobs, s45, src));
    CHECK(std::fabs(src[1]) < 1e-12 * i);
    CHECK(std::fabs(std::fabs(src[2]) - i) < 1e-3 * i);
}

TEST_CASE("pol_scatter keeps n, s orthonormal and the polarization <= 1") {
    Rayleigh  r;
    PhotonRng rng{11, 3};
    double    n[3] = {0, 0, 1};
    Stokes    st;
    REQUIRE(make_s_vector(n, st.s));
    double qmax = 0;
    for (int k = 0; k < 20000; ++k) {
        REQUIRE(pol_scatter(r.p, rng, 0, 0, 1, st, n));
        REQUIRE(unit_pair(n, st.s));
        const double p2 = st.q * st.q + st.u * st.u + st.v * st.v;
        REQUIRE(p2 <= 1 + 1e-12);
        qmax = std::max(qmax, std::sqrt(p2));
    }
    CHECK(qmax > 0.9); // single Rayleigh scattering polarizes up to 100%
}
