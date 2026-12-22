// Model data exported from the Fortran code: the engine's own copies of the
// grid, kept for the rest of the process, and views of the cell fields.
#pragma once

#include <radmc/buffer.hpp>
#include <radmc/dust.hpp>
#include <radmc/emission.hpp>
#include <radmc/field.hpp>
#include <radmc/octree.hpp>
#include <radmc/table.hpp>
#include <radmc_engine.h>

namespace radmc {

struct Model {
    Buffer<double> xi[3]; // owns the interfaces that grid points to
    RegularGrid    grid{};
    // Oct-tree, if the grid has one (tree.base == grid)
    Buffer<int>    child0, cell, level, ixyzf, nbr, node;
    Octree         tree{};
    bool           has_tree = false;
    // Cell fields, by RADMC_FIELD_*
    Field<double>  field[RADMC_NFIELDS];
    // Dust opacities: copies of the Fortran tables
    Buffer<double> freq, kabs, ksca, g, ofreq, okabs, oksca, og;
    Buffer<int>    own0, nown;
    DustOpacity    dust{};
    // Tables, by RADMC_TABLE_* and RADMC_ITABLE_*
    Table<double>  table[RADMC_NTABLES];
    Table<int>     itable[RADMC_NITABLES];

    EmissionDb     emission() const {
        return {table[RADMC_TABLE_DB_TEMP].view(),
            table[RADMC_TABLE_DB_ENERTEMP].view(),
            table[RADMC_TABLE_DB_LOGENERTEMP].view()};
    }
};

Model &model();

} // namespace radmc
