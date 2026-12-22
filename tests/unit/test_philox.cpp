#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <radmc/philox.hpp>

using namespace radmc;

// Known-answer vectors of Random123 (kat_vectors, philox4x32_10)
TEST_CASE("philox4x32 matches the Random123 known answers") {
    std::uint32_t ctr[3][4] = {
        {         0,          0,          0,          0},
        {0xffffffff, 0xffffffff, 0xffffffff, 0xffffffff},
        {0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344},
    };
    std::uint32_t key[3][2] = {
        {         0,          0},
        {0xffffffff, 0xffffffff},
        {0xa4093822, 0x299f31d0},
    };
    std::uint32_t out[3][4] = {
        {0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8},
        {0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd},
        {0xd16cfe09, 0x94fdcceb, 0x5001e420, 0x24126ea1},
    };
    for (int k = 0; k < 3; ++k) {
        auto [c0, c1, c2, c3] = ctr[k];
        U32x4 r = philox4x32({c0, c1, c2, c3}, key[k][0], key[k][1]);
        for (int i = 0; i < 4; ++i) CHECK(r.v[i] == out[k][i]);
    }
}

TEST_CASE("PhotonRng is reproducible and depends on seed and id") {
    PhotonRng a{1, 7}, b{1, 7}, c{2, 7}, d{1, 8};
    for (int i = 0; i < 100; ++i) {
        double x = a.uniform();
        CHECK(x == b.uniform());
        CHECK(x != c.uniform());
        CHECK(x != d.uniform());
    }
    CHECK(a.ctr == 100);
    PhotonRng e{1, 7, 99}; // resumes where a was before its last draw
    a.ctr = 99;
    CHECK(e.uniform() == a.uniform());
}

// n = 10^6 draws: mean, 100-bin chi^2 and correlations (lag 1 along a
// photon, and across neighbouring photon ids) within 5 sigma.
TEST_CASE("PhotonRng is uniform in (0, 1) and uncorrelated") {
    const int n = 1'000'000, nbin = 100, nid = 1000;
    double    sum = 0, lag = 0, cross = 0, bins[nbin] = {};
    double    prev = 0.5, lo = 1, hi = 0;
    for (int i = 0; i < nid; ++i) {
        PhotonRng r{42, std::uint64_t(i)}, s{42, std::uint64_t(i) + 1};
        for (int j = 0; j < n / nid; ++j) {
            double x             = r.uniform();
            lo                   = std::fmin(lo, x);
            hi                   = std::fmax(hi, x);
            sum                 += x;
            bins[int(x * nbin)] += 1;
            lag                 += (x - 0.5) * (prev - 0.5);
            cross               += (x - 0.5) * (s.uniform() - 0.5);
            prev                 = x;
        }
    }
    CHECK(lo > 0);
    CHECK(hi < 1);
    // mean: sigma = sqrt(1/12/n); products of two centred uniforms: 1/12
    CHECK(std::abs(sum / n - 0.5) < 5 * std::sqrt(1.0 / 12 / n));
    CHECK(std::abs(lag / n) < 5 / 12.0 / std::sqrt(n));
    CHECK(std::abs(cross / n) < 5 / 12.0 / std::sqrt(n));
    double chi2 = 0, e = double(n) / nbin;
    for (double b : bins) chi2 += (b - e) * (b - e) / e;
    // 99 degrees of freedom: mean 99, sigma sqrt(198)
    CHECK(std::abs(chi2 - 99) < 5 * std::sqrt(198.0));
}
