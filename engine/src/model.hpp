// Model data exported from the Fortran code: the engine's own copies, kept
// for the rest of the process.
#pragma once

#include <radmc/buffer.hpp>
#include <radmc/grid.hpp>

namespace radmc {

struct Model {
    Buffer<double> xi[3]; // owns the interfaces that grid points to
    RegularGrid    grid{};
};

Model &model();

} // namespace radmc
