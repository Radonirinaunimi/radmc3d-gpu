#include <catch2/catch_test_macros.hpp>
#include <radmc/core.hpp>
#include <type_traits>

using namespace radmc;

TEST_CASE("Prec is double throughout") {
    STATIC_REQUIRE(std::is_same_v<Prec::Geom, double>);
    STATIC_REQUIRE(std::is_same_v<Prec::Phys, double>);
    STATIC_REQUIRE(std::is_same_v<Prec::Acc, double>);
}

TEST_CASE("View reads and writes the array it views") {
    double       a[3] = {1, 2, 3};
    View<double> v{a, 3};
    v[1] = 5;
    CHECK(a[1] == 5);
    CHECK(View<const double>{a, 3}[2] == 3);
}
