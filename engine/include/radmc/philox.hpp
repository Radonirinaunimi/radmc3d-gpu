// Philox4x32-10 counter-based random numbers (Salmon et al., SC'11, the
// algorithm of Random123), and the per-photon stream built on it.
#pragma once

#include <cstdint>
#include <radmc/core.hpp>

namespace radmc {

struct U32x4 {
    std::uint32_t v[4];
};

// 128 random bits from a 128-bit counter and a 64-bit key.
RADMC_HD U32x4 philox4x32(U32x4 c, std::uint32_t k0, std::uint32_t k1) {
    for (int r = 0; r < 10; ++r) {
        if (r > 0) {
            k0 += 0x9E3779B9u;
            k1 += 0xBB67AE85u;
        }
        std::uint64_t p0  = std::uint64_t{0xD2511F53u} * c.v[0];
        std::uint64_t p1  = std::uint64_t{0xCD9E8D57u} * c.v[2];
        std::uint32_t hi0 = p0 >> 32, lo0 = p0, hi1 = p1 >> 32, lo1 = p1;
        c = {hi1 ^ c.v[1] ^ k0, lo1, hi0 ^ c.v[3] ^ k1, lo0};
    }
    return c;
}

// Random stream of one photon package: it depends only on the run seed and
// the photon's global id, not on the thread, rank or GPU that traces it.
// ctr counts the draws made so far, so it is all the state to store.
struct PhotonRng {
    std::uint32_t   seed;
    std::uint64_t   id;
    std::uint32_t   ctr = 0;

    // Uniform double in the open interval (0, 1), with 53 random bits.
    // One Philox call per draw, using 64 of its 128 bits.
    RADMC_HD double uniform() {
        U32x4 c = {ctr++, seed, 0, 0};
        U32x4 r = philox4x32(c, std::uint32_t(id), std::uint32_t(id >> 32));
        std::uint64_t u = (std::uint64_t{r.v[0]} << 32 | r.v[1]) >> 11;
        return (double(u) + 0.5) * 0x1p-53;
    }
};

} // namespace radmc
