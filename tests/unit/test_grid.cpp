#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <radmc/grid.hpp>

using namespace radmc;

TEST_CASE("find_cell: a point on an interface belongs to the lower cell") {
    double xi[4] = {0, 1, 2, 3};
    CHECK(find_cell(xi, 3, -1) == -1);
    CHECK(find_cell(xi, 3, 0) == -1); // the lower edge is outside
    CHECK(find_cell(xi, 3, 0.5) == 0);
    CHECK(find_cell(xi, 3, 1) == 0);
    CHECK(find_cell(xi, 3, 2.5) == 2);
    CHECK(find_cell(xi, 3, 3) == 2);
    CHECK(find_cell(xi, 3, 3.5) == 3);
}

TEST_CASE("RegularGrid volumes and cell ids") {
    double      x[3] = {0, 1, 3}, y[2] = {0, 2}, z[3] = {0, 3, 7};
    RegularGrid g{
        0,
        {2, 1, 2},
        {},
        {x, y, z}
    };
    CHECK(g.volume(0) == 1 * 2 * 3);
    CHECK(g.volume(3) == 2 * 2 * 4); // ix = 1, iz = 1
    CHECK(g.locate(2, 1, 5) == 3);
    CHECK(g.locate(2, 1, 8) == -1);
    g.coord = 10; // 1-D plane-parallel: only z counts
    CHECK(g.volume(3) == 4);
    g.coord = 20; // 2-D pencil-parallel: y and z
    CHECK(g.volume(3) == 2 * 4);
    double      r[2] = {1, 2}, t[2] = {0, M_PI / 2}, p[3] = {0, M_PI, 2 * M_PI};
    RegularGrid s{
        100,
        {    1,     1,    2},
        {false, false, true},
        {    r,     t,    p}
    };
    CHECK(std::abs(s.volume(1) - 7.0 / 3 * M_PI) < 1e-14); // half a hemisphere
    CHECK(s.locate(0, -1.5, 0.1) == 1);                    // phi = 3 pi / 2
    CHECK(s.locate(1.5, 0.1, 0) == 0);   // the equator is inside
    CHECK(s.locate(1.5, 0, 0) == 1);     // phi = 0 wraps to the last phi cell
    CHECK(s.locate(1.5, 0, -0.1) == -1); // below it is not (no mirroring)
}
