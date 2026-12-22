#include <catch2/catch_test_macros.hpp>
#include <radmc/buffer.hpp>

using namespace radmc;

TEST_CASE("Host buffers copy, move and check sizes") {
    Buffer<int> a(5), b(5), c(4);
    for (int i = 0; i < 5; ++i) a.data()[i] = i * i;
    deep_copy(b, a);
    CHECK(b.view()[4] == 16);
    CHECK_THROWS_AS(deep_copy(c, a), std::invalid_argument);
    Buffer<int> d = std::move(b);
    CHECK(d.size() == 5);
    CHECK(b.data() == nullptr);
    CHECK(d.data()[3] == 9);
}

#ifdef RADMC_CUDA
TEST_CASE("Data round-trips through device and pinned memory bitwise") {
    const std::size_t             n = 1 << 20;
    Buffer<double>                h(n), back(n);
    Buffer<double, Space::Device> d1(n), d2(n);
    Buffer<double, Space::Pinned> p(n);
    for (std::size_t i = 0; i < n; ++i) h.data()[i] = 1.0 / (i + 1);
    deep_copy(d1, h);
    deep_copy(d2, d1);
    deep_copy(p, d2);
    deep_copy(back, p);
    CHECK(std::memcmp(h.data(), back.data(), n * sizeof(double)) == 0);
}

TEST_CASE("CUDA errors throw") {
    using Huge = Buffer<char, Space::Device>;
    CHECK_THROWS_AS(Huge(std::size_t{1} << 50), std::runtime_error);
}
#endif
