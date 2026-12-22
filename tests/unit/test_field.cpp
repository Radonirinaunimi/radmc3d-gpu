#include <catch2/catch_test_macros.hpp>
#include <radmc/field.hpp>

using namespace radmc;

TEST_CASE("Fields read a(ncomp, ncells) in place") {
    double        a[6] = {1, 2, 3, 4, 5, 6}; // 3 cells, 2 components
    Field<double> f;
    CHECK(f.version() == 0);
    f.set(a, 3, 2);
    CHECK(f.version() == 1);
    CHECK(f.host().data == a);
    CHECK(f.host()(2, 0) == 5);
    CHECK(f.host()(1, 1) == 4);
    a[3] = 40; // seen without a copy
    CHECK(f.host()(1, 1) == 40);
}

#ifdef RADMC_CUDA
TEST_CASE("Device copies are uploaded once per change") {
    double        a[4] = {1, 2, 3, 4}, b[4];
    Field<double> f;
    f.set(a, 4, 1);
    auto down = [&] {
        RADMC_CUDA_CHECK(
            cudaMemcpy(b, f.device().data, sizeof b, cudaMemcpyDeviceToHost));
        return b[2];
    };
    CHECK(down() == 3);
    CHECK(down() == 3);
    CHECK(f.uploads() == 1);
    a[2] = 30; // not reported yet: the device copy is stale
    CHECK(down() == 3);
    f.set(a, 4, 1);
    CHECK(down() == 30);
    CHECK(f.uploads() == 2);
}
#endif
