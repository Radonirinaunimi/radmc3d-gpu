// Owning arrays in host, pinned host or device memory, and copies between
// them. Pinned and device memory need a CUDA build (RADMC_CUDA).
#pragma once

#include <cstdlib>
#include <cstring>
#include <new>
#include <radmc/core.hpp>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#ifdef RADMC_CUDA
#include <cuda_runtime.h>
// Throws std::runtime_error if a CUDA runtime call fails. It also resets
// CUDA's last error, so that a later cudaGetLastError() does not report it.
#define RADMC_CUDA_CHECK(call)                                                 \
    do {                                                                       \
        cudaError_t e_ = (call);                                               \
        if (e_ != cudaSuccess) {                                               \
            cudaGetLastError();                                                \
            throw std::runtime_error(std::string(#call) + ": " +               \
                                     cudaGetErrorString(e_) + " at " +         \
                                     __FILE__ ":" + std::to_string(__LINE__)); \
        }                                                                      \
    } while (0)
#endif

namespace radmc {

enum class Space { Host, Pinned, Device };

template <class T, Space S = Space::Host> class Buffer {
    static_assert(std::is_trivially_copyable_v<T>);
#ifndef RADMC_CUDA
    static_assert(S == Space::Host, "pinned/device memory needs RADMC_CUDA");
#endif
    T          *p_ = nullptr;
    std::size_t n_ = 0;

  public:
    Buffer() = default;
    explicit Buffer(std::size_t n) : n_(n) {
        void *p = nullptr;
        if constexpr (S == Space::Host) {
            if (n && !(p = std::malloc(n * sizeof(T)))) throw std::bad_alloc();
        }
#ifdef RADMC_CUDA
        // no CUDA call without memory: the first one creates a context
        else if constexpr (S == Space::Pinned) {
            if (n) RADMC_CUDA_CHECK(cudaMallocHost(&p, n * sizeof(T)));
        } else if (n) RADMC_CUDA_CHECK(cudaMalloc(&p, n * sizeof(T)));
#endif
        p_ = static_cast<T *>(p);
    }
    ~Buffer() {
        if constexpr (S == Space::Host) std::free(p_);
#ifdef RADMC_CUDA
        else if constexpr (S == Space::Pinned) {
            if (p_) cudaFreeHost(p_);
        } else if (p_) cudaFree(p_);
#endif
    }
    Buffer(Buffer &&o) noexcept { *this = std::move(o); }
    Buffer &operator=(Buffer &&o) noexcept {
        std::swap(p_, o.p_);
        std::swap(n_, o.n_);
        return *this;
    }

    T          *data() const { return p_; }
    std::size_t size() const { return n_; }
    View<T>     view() const { return {p_, n_}; }
};

// Copies src into dst, which must have the same size, between any spaces.
template <class T, Space D, Space S>
void deep_copy(Buffer<T, D> &dst, const Buffer<T, S> &src) {
    if (dst.size() != src.size())
        throw std::invalid_argument("deep_copy: sizes differ");
    std::size_t bytes = src.size() * sizeof(T);
    if constexpr (D == Space::Host && S == Space::Host) {
        if (bytes) std::memcpy(dst.data(), src.data(), bytes);
    }
#ifdef RADMC_CUDA
    else
        RADMC_CUDA_CHECK(
            cudaMemcpy(dst.data(), src.data(), bytes, cudaMemcpyDefault));
#endif
}

} // namespace radmc
