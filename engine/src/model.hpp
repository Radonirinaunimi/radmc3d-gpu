// Model data exported from the Fortran code: the engine's own copies of the
// grid, kept for the rest of the process, and views of the cell fields.
#pragma once

#include <radmc/buffer.hpp>
#include <radmc/field.hpp>
#include <radmc/octree.hpp>
#include <radmc_engine.h>

namespace radmc {

struct Model {
    Buffer<double> xi[3]; // owns the interfaces that grid points to
    RegularGrid    grid{};
    // Oct-tree, if the grid has one (tree.base == grid)
    Buffer<int>    child0, cell, level, ixyzf, nbr;
    Octree         tree{};
    bool           has_tree = false;
    // Cell fields, by RADMC_FIELD_*
    Field<double>  field[RADMC_NFIELDS];
};

Model &model();

} // namespace radmc
