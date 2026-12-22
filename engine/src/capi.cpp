#include <cstdio>
#include <radmc/buffer.hpp>
#include <radmc_engine.h>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

std::string describe(int backend) {
    if (backend == RADMC_BACKEND_CPU) {
#ifdef _OPENMP
        return "cpu, " + std::to_string(omp_get_max_threads()) +
               " OpenMP threads";
#else
        return "cpu, 1 thread (engine built without OpenMP)";
#endif
    }
    if (backend != RADMC_BACKEND_CUDA)
        throw std::invalid_argument(
            "unknown backend " + std::to_string(backend));
#ifdef RADMC_CUDA
    int n = 0, dev = 0;
    RADMC_CUDA_CHECK(cudaGetDeviceCount(&n));
    RADMC_CUDA_CHECK(cudaGetDevice(&dev));
    RADMC_CUDA_CHECK(cudaFree(nullptr)); // creates the context now
    cudaDeviceProp p;
    RADMC_CUDA_CHECK(cudaGetDeviceProperties(&p, dev));
    return "cuda, device " + std::to_string(dev) + " of " + std::to_string(n) +
           ": " + p.name + " (compute capability " + std::to_string(p.major) +
           "." + std::to_string(p.minor) + ")";
#else
    throw std::runtime_error("this radmc3d was built without CUDA "
                             "(configure with -DRADMC_CUDA=ON)");
#endif
}

} // namespace

extern "C" int radmc_engine_init(int abi, int backend, char *msg, int len) {
    int         status = 1;
    std::string text;
    try {
        if (abi != RADMC_ENGINE_ABI)
            throw std::runtime_error("engine interface version " +
                                     std::to_string(abi) +
                                     " requested, but the engine has " +
                                     std::to_string(RADMC_ENGINE_ABI));
        text   = describe(backend);
        status = 0;
    } catch (const std::exception &e) { text = e.what(); }
    std::snprintf(msg, len, "%s", text.c_str());
    return status;
}
