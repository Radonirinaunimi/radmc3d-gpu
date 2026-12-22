// Compiled by nvcc in CUDA builds, so that it also tests the device paths.
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <radmc/launch.hpp>
#include <radmc/philox.hpp>

using namespace radmc;

// n photons each add 1 to a random bin and energy x to a total; pol is Host
// or Cuda and hist/energy are views of memory that pol can reach.
template <class P>
void tally(P pol, std::size_t n, View<std::uint64_t> hist, View<double> e) {
    std::size_t nbin = hist.size;
    launch(
        pol,
        n,
        RADMC_LAMBDA(std::size_t i) {
            double x = PhotonRng{3, i}.uniform();
            atomic_add(&hist[std::size_t(x * nbin)], 1);
            atomic_add(&e[0], x);
        });
}

// sum 1/k^2 for k <= 10^7 (exact, rounded to double); a double sum of 10^7
// terms in any order is within ~1e-12 of it
const double harmonic2_1e7 = 1.6449339668482315;

TEST_CASE("Host launch, atomics and sum") {
    Buffer<std::uint64_t> hist(100);
    Buffer<double>        e(1);
    std::fill_n(hist.data(), 100, 0);
    e.data()[0] = 0;
    tally(Host{}, 1'000'000, hist.view(), e.view());
    std::uint64_t total = 0;
    for (std::size_t b = 0; b < 100; ++b) total += hist.data()[b];
    CHECK(total == 1'000'000);
    CHECK(std::abs(e.data()[0] / 1e6 - 0.5) < 2e-3);
    double s = reduce_sum(
        Host{},
        10'000'000,
        RADMC_LAMBDA(
            std::size_t i) { return 1.0 / double(i + 1) / double(i + 1); });
    CHECK(std::abs(s - harmonic2_1e7) < 1e-11);
}

#ifdef __CUDACC__
TEST_CASE("CUDA histogram == host bitwise, energy sum within 1e-12") {
    const std::size_t                    n = 1'000'000, nbin = 100;
    Buffer<std::uint64_t>                hh(nbin), dh(nbin);
    Buffer<double>                       he(1), de(1);
    Buffer<std::uint64_t, Space::Device> gh(nbin);
    Buffer<double, Space::Device>        ge(1);
    std::fill_n(hh.data(), nbin, 0);
    he.data()[0] = 0;
    deep_copy(gh, hh);
    deep_copy(ge, he);
    tally(Host{}, n, hh.view(), he.view());
    tally(Cuda{}, n, gh.view(), ge.view());
    deep_copy(dh, gh);
    deep_copy(de, ge);
    CHECK(std::equal(hh.data(), hh.data() + nbin, dh.data()));
    CHECK(std::abs(de.data()[0] / he.data()[0] - 1) < 1e-12);
}

TEST_CASE("CUDA sum agrees with the host within 1e-12") {
    auto f = RADMC_LAMBDA(std::size_t i) {
        return 1.0 / double(i + 1) / double(i + 1);
    };
    double h = reduce_sum(Host{}, 10'000'000, f);
    double d = reduce_sum(Cuda{}, 10'000'000, f);
    CHECK(std::abs(d / h - 1) < 1e-12);
    CHECK(std::abs(d - harmonic2_1e7) < 1e-11);
}

TEST_CASE("PhotonRng gives the same numbers on host and device") {
    const std::size_t             n = 1 << 20;
    Buffer<double>                h(n), back(n);
    Buffer<double, Space::Device> d(n);
    View<double>                  hv = h.view(), dv = d.view();
    // 4 draws per photon, photon ids above 2^32 to use the key's high word
    auto                          draw = RADMC_LAMBDA(std::size_t i) {
        PhotonRng r{7, (std::uint64_t{1} << 40) + i / 4, std::uint32_t(i % 4)};
        return r.uniform();
    };
    for (std::size_t i = 0; i < n; ++i) hv[i] = draw(i);
    launch(Cuda{}, n, RADMC_LAMBDA(std::size_t i) { dv[i] = draw(i); });
    deep_copy(back, d);
    CHECK(std::memcmp(h.data(), back.data(), n * sizeof(double)) == 0);
}
#endif
