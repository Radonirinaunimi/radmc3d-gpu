// Tables copied from the Fortran code, such as the sampling tables of the
// radiation sources: Fortran arrays a(n0, n1), with any further dimensions
// folded into n1.
#pragma once

#include <radmc/buffer.hpp>

namespace radmc {

template <class T> struct TableView {
    const T          *a  = nullptr;
    std::size_t       n0 = 0, n1 = 0; // 0 x 0: not set (absent in Fortran)
    // Value (i, j), 0-based: Fortran's a(i + 1, j + 1)
    RADMC_HD const T &operator()(std::size_t i, std::size_t j = 0) const {
        return a[i + n0 * j];
    }
};

template <class T> struct Table {
    Buffer<T>    data;
    std::size_t  n0 = 0, n1 = 0;
    TableView<T> view() const { return {data.data(), n0, n1}; }
};

} // namespace radmc
