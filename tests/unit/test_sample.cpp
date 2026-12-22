#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <functional>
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
