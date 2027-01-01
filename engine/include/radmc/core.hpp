// Core of the RADMC-3D engine: the macro that marks functions callable from
// both host and device, the precision policy and a non-owning array view.
#pragma once

#include <cstddef>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define RADMC_HD __host__ __device__ inline
#define RADMC_D  __device__ inline
#else
#define RADMC_HD inline
#define RADMC_D  inline
#endif

namespace radmc {

// Threads per block of a GPU launch (whole warps)
constexpr int launch_block = 256;

// Floating-point types of the physics code. Geometry stays double; a float
// profile for Phys and Acc is only added if it is measured to pay off.
struct Prec {
    using Geom = double; // positions, path lengths, interface solves
    using Phys = double; // opacities, densities, source functions
    using Acc  = double; // tallies
};

// Non-owning view of a contiguous array, in host or device memory.
template <class T> struct View {
    T          *data = nullptr;
    std::size_t size = 0;
    RADMC_HD T &operator[](std::size_t i) const { return data[i]; }
};

} // namespace radmc
