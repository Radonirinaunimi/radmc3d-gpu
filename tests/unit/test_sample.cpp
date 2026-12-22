#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <functional>
#include <radmc/emit.hpp>
#include <radmc/philox.hpp>
#include <radmc/sample.hpp>
#include <vector>

using namespace radmc;

// Kolmogorov-Smirnov: true if the samples x fit the CDF at the 1% level
static bool ks(std::vector<double>       x,
    const std::function<double(double)> &cdf) {
    std::sort(x.begin(), x.end());
    const double n = x.size();
    double       d = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        d = std::max({d,
            std::fabs(cdf(x[i]) - i / n),
            std::fabs(cdf(x[i]) - (i + 1) / n)});
    return d < 1.63 / std::sqrt(n);
}

TEST_CASE("random_dir is isotropic") {
    const double        pi = 3.14159265358979323846;
    PhotonRng           rng{7, 1};
    std::vector<double> z, phi;
    for (int i = 0; i < 100000; ++i) {
        double d[3];
        random_dir(rng, d);
        REQUIRE(std::fabs(d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - 1) < 1e-14);
        z.push_back(d[2]);
        phi.push_back(std::atan2(d[1], d[0]));
    }
    CHECK(ks(z, [](double t) { return (t + 1) / 2; }));
    CHECK(ks(phi, [pi](double t) { return (t + pi) / (2 * pi); }));
}

TEST_CASE("hg_random_dir follows Henyey-Greenstein") {
    for (double g : {0.6, -0.3}) {
        PhotonRng           rng{7, 2};
        std::vector<double> mu;
        for (int i = 0; i < 100000; ++i) {
            double d[3];
            hg_random_dir(rng, g, d);
            mu.push_back(d[0]);
        }
        CHECK(ks(mu, [g](double m) {
            return (1 - g * g) / (2 * g) *
                   (1 / std::sqrt(1 + g * g - 2 * g * m) - 1 / (1 + g));
        }));
        double s = 0; // phase function: its mean over mu is 1
        for (int i = 0; i < 20000; ++i)
            s += hg_phasefunc(g, -1 + (i + 0.5) / 10000);
        CHECK(std::fabs(s / 20000 - 1) < 1e-6);
    }
}

TEST_CASE("rotate_vec turns (1, 0, 0) to d and keeps lengths") {
    PhotonRng rng{7, 3};
    for (int i = 0; i < 1000; ++i) {
        double d[3], v[3] = {1, 0, 0}, w[3];
        random_dir(rng, d);
        rotate_vec(v, d);
        for (int e = 0; e < 3; ++e) CHECK(std::fabs(v[e] - d[e]) < 1e-14);
        random_dir(rng, w);
        rotate_vec(w, d);
        CHECK(std::fabs(w[0] * w[0] + w[1] * w[1] + w[2] * w[2] - 1) < 1e-14);
    }
}

// Counts within 5 sigma of n p (binomial)
static bool near(long k, double n, double p) {
    return std::fabs(k - n * p) < 5 * std::sqrt(n * p * (1 - p)) + 1;
}

TEST_CASE("emit_star: luminosity, spectrum, Lambertian spheres, cones") {
    // Star 0 at the origin (r = 2), star 1 off it, star 2 far away with a
    // cone of fraclum 0.01 towards the containing sphere at (1, 0, 0)
    const double pos[9] = {0, 0, 0, 3, 1, 0, 0, 0, 1e6}, r[3] = {2, 1, 1};
    const double frac[3] = {1, 1, 0.01}, cum[4] = {0, 0.2, 0.7, 1};
    const double spec[15] =
        {0, 0.1, 0.5, 0.6, 1, 0, 0.25, 0.5, 0.75, 1, 0, 0, 0, 0.5, 1},
                 cs[4] = {1, 0, 0, 10};
    const int cell[3]  = {5, 0, 0};
    auto      tv       = [](const auto *a, std::size_t n0, std::size_t n1 = 1) {
        return TableView<std::remove_cv_t<std::remove_pointer_t<decltype(a)>>>{
            a,
            n0,
            n1};
    };
    Stars     s{tv(pos, 3, 3),
        tv(r, 3),
        tv(frac, 3),
        tv(cum, 4),
        tv(spec, 5, 3),
        tv(cs, 4),
        tv(cell, 3)};
    const int n = 100000;
    for (bool sphere : {false, true}) {
        s.sphere = sphere;
        PhotonRng           rng{7, 4};
        long                nstar[3] = {}, nfreq[3][4] = {};
        std::vector<double> mu, z, cone;
        for (int i = 0; i < n; ++i) {
            Launch l;
            REQUIRE(emit_star(rng, s, false, true, l));
            const int k = l.star, f = star_freq(rng, s, k);
            ++nstar[k], ++nfreq[k][f];
            if (k == 2) {
                const double p[3] = {1, 0, -1e6}, lp = std::sqrt(1 + 1e12);
                cone.push_back((l.d[0] * p[0] + l.d[2] * p[2]) / lp);
            } else if (sphere) {
                double p[3];
                for (int e = 0; e < 3; ++e)
                    p[e] = (l.x[e] - pos[3 * k + e]) / r[k];
                z.push_back(p[2]);
                mu.push_back(p[0] * l.d[0] + p[1] * l.d[1] + p[2] * l.d[2]);
                CHECK(l.cell == -1);
            } else CHECK(l.cell == cell[k] - 1);
        }
        for (int k = 0; k < 3; ++k) {
            CHECK(near(nstar[k], n, cum[k + 1] - cum[k]));
            for (int f = 0; f < 4; ++f)
                CHECK(near(nfreq[k][f],
                    nstar[k],
                    spec[5 * k + f + 1] - spec[5 * k + f]));
        }
        CHECK(ks(cone, [](double c) { return (c - 0.98) / 0.02; }));
        if (sphere) {
            CHECK(ks(z, [](double t) { return (t + 1) / 2; }));
            CHECK(ks(mu, [](double m) { return m * m; }));
        }
    }
}
