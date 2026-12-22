// Model data exported from the Fortran code: the engine's own copies, kept
// for the rest of the process.
#pragma once

#include <radmc/buffer.hpp>
#include <radmc/octree.hpp>

namespace radmc {

struct Model {
    Buffer<double> xi[3]; // owns the interfaces that grid points to
    RegularGrid    grid{};
    // Oct-tree, if the grid has one (tree.base == grid)
    Buffer<int>    child0, cell, level, ixyzf, nbr;
    Octree         tree{};
    bool           has_tree = false;
};

Model &model();

} // namespace radmc
