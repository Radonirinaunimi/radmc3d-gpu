// Parallel loops on the host (OpenMP) or a CUDA device, with the atomics and
// sums they need. The loop body is a RADMC_LAMBDA(std::size_t i) { ... }.
#pragma once

#include <cstddef>
#include <cstdint>
#include <radmc/buffer.hpp>

#ifdef __CUDACC__
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/transform_reduce.h>
#define RADMC_LAMBDA [=] __host__ __device__
#else
#define RADMC_LAMBDA [=]
#endif

namespace radmc {

// Host: OpenMP threads, as many as omp_set_num_threads (setthreads) gives.
// Cuda: the current CUDA device; calls return when the kernel is done.
struct Host {
    static constexpr Space space = Space::Host;
};
struct Cuda {
    static constexpr Space space = Space::Device;
};

template <class F> void launch(Host, std::size_t n, F f) {
    std::size_t i;
#pragma omp parallel for
    for (i = 0; i < n; ++i) f(i);
}

template <class F> double reduce_sum(Host, std::size_t n, F f) {
    double s = 0;
#pragma omp parallel for reduction(+ : s)
    for (std::size_t i = 0; i < n; ++i) s += f(i);
    return s;
}

#ifdef __CUDACC__
template <class F> __global__ void launch_kernel(std::size_t n, F f) {
    std::size_t i = std::size_t{blockIdx.x} * blockDim.x + threadIdx.x;
    if (i < n) f(i);
}

template <class F> void launch(Cuda, std::size_t n, F f) {
    if (n == 0) return;
    launch_kernel<<<(n + launch_block - 1) / launch_block, launch_block>>>(n,
        f);
    RADMC_CUDA_CHECK(cudaGetLastError());
    RADMC_CUDA_CHECK(cudaDeviceSynchronize());
}

template <class F> double reduce_sum(Cuda, std::size_t n, F f) {
    thrust::counting_iterator<std::size_t> i(0);
    return thrust::transform_reduce(thrust::device,
        i,
        i + n,
        f,
        0.0,
        thrust::plus<double>());
}
#endif

RADMC_HD void atomic_add(double *p, double v) {
#ifdef __CUDA_ARCH__
    atomicAdd(p, v);
#else
#pragma omp atomic
    *p += v;
#endif
}

// *p, while other threads add to it (on a GPU not from a stale cache)
RADMC_HD double atomic_read(const double *p) {
#ifdef __CUDA_ARCH__
    return *static_cast<const volatile double *>(p);
#else
    double v;
#pragma omp atomic read
    v = *p;
    return v;
#endif
}

RADMC_HD void atomic_write(double *p, double v) {
#ifdef __CUDA_ARCH__
    *static_cast<volatile double *>(p) = v;
#else
#pragma omp atomic write
    *p = v;
#endif
}

// *p = v if *p == old; false if not
RADMC_HD bool atomic_cas(double *p, double old, double v) {
#ifdef __CUDA_ARCH__
    const auto o = static_cast<unsigned long long>(__double_as_longlong(old));
    return atomicCAS(reinterpret_cast<unsigned long long *>(p),
               o,
               static_cast<unsigned long long>(__double_as_longlong(v))) == o;
#else
    return __atomic_compare_exchange(p,
        &old,
        &v,
        false,
        __ATOMIC_SEQ_CST,
        __ATOMIC_SEQ_CST);
#endif
}

// *p += v, returning the old *p
RADMC_HD std::uint64_t atomic_fetch_add(std::uint64_t *p, std::uint64_t v) {
#ifdef __CUDA_ARCH__
    return atomicAdd(reinterpret_cast<unsigned long long *>(p), v);
#else
    std::uint64_t o;
#pragma omp atomic capture
    {
        o   = *p;
        *p += v;
    }
    return o;
#endif
}

// *p = v, returning the old *p
RADMC_HD std::uint64_t atomic_exchange(std::uint64_t *p, std::uint64_t v) {
#ifdef __CUDA_ARCH__
    return atomicExch(reinterpret_cast<unsigned long long *>(p), v);
#else
    std::uint64_t o;
#pragma omp atomic capture
    {
        o  = *p;
        *p = v;
    }
    return o;
#endif
}

RADMC_HD void atomic_add(std::uint64_t *p, std::uint64_t v) {
#ifdef __CUDA_ARCH__
    static_assert(sizeof(std::uint64_t) == sizeof(unsigned long long));
    atomicAdd(reinterpret_cast<unsigned long long *>(p), v);
#else
#pragma omp atomic
    *p += v;
#endif
}

} // namespace radmc
