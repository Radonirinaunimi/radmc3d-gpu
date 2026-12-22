// Cell fields owned by the Fortran code (dust density and temperature, cell
// volumes). The engine reads the Fortran array in place, without a copy. A
// device copy is made on first use and refreshed only after the Fortran
// code reports a change (set), which raises the version.
#pragma once

#include <radmc/buffer.hpp>

namespace radmc {

// ncomp values per cell (e.g. one per dust species), as Fortran's
// a(ncomp, ncells): value (cell, comp) is at comp + ncomp * cell
template <class T> struct CellView {
    const T          *data  = nullptr;
    int               ncomp = 1;
    RADMC_HD const T &operator()(std::size_t cell, int comp = 0) const {
        return data[comp + std::size_t(ncomp) * cell];
    }
};

template <class T> class Field {
    CellView<T> host_{};
    std::size_t ncells_  = 0;
    unsigned    version_ = 0; // 0: not set
#ifdef RADMC_CUDA
    Buffer<T, Space::Device> dev_;
    unsigned                 dev_version_ = 0, uploads_ = 0;
#endif

  public:
    // The Fortran array a(ncomp, ncells) is new, has moved or has changed
    void set(const T *a, std::size_t ncells, int ncomp) {
        host_   = {a, ncomp};
        ncells_ = ncells;
        ++version_;
    }
    CellView<T> host() const { return host_; }
    std::size_t ncells() const { return ncells_; }
    unsigned    version() const { return version_; }
#ifdef RADMC_CUDA
    // The device copy, uploaded first if it is older than the host array
    CellView<T> device() {
        if (dev_version_ != version_) {
            std::size_t n = ncells_ * host_.ncomp;
            if (dev_.size() != n) dev_ = Buffer<T, Space::Device>(n);
            RADMC_CUDA_CHECK(cudaMemcpy(dev_.data(),
                host_.data,
                n * sizeof(T),
                cudaMemcpyHostToDevice));
            dev_version_ = version_;
            ++uploads_;
        }
        return {dev_.data(), host_.ncomp};
    }
    unsigned uploads() const { return uploads_; }
#endif
};

} // namespace radmc
