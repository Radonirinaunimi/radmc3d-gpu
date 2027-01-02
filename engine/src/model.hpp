// Model data exported from the Fortran code: the engine's own copies of the
// grid, kept for the rest of the process, and views of the cell fields.
#pragma once

#include <radmc/buffer.hpp>
#include <radmc/camera.hpp>
#include <radmc/dust.hpp>
#include <radmc/emission.hpp>
#include <radmc/emit.hpp>
#include <radmc/field.hpp>
#include <radmc/lines.hpp>
#include <radmc/mono.hpp>
#include <radmc/nlte.hpp>
#include <radmc/octree.hpp>
#include <radmc/raytrace.hpp>
#include <radmc/sample.hpp>
#include <radmc/table.hpp>
#include <radmc/thermal.hpp>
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

    Spheres        spheres() const {
        return {table[RADMC_TABLE_RAY_SPHERES].view(),
            itable[RADMC_ITABLE_RAY_SPHIDX].view()};
    }
    SpherFaces spher_faces() const {
        auto t = [&](int id) { return table[id].view(); };
        return {t(RADMC_TABLE_RAY_SINTSQ1),
            t(RADMC_TABLE_RAY_SINTSQ2),
            t(RADMC_TABLE_RAY_COSTSQ1),
            t(RADMC_TABLE_RAY_COSTSQ2),
            t(RADMC_TABLE_RAY_SINP1),
            t(RADMC_TABLE_RAY_SINP2),
            t(RADMC_TABLE_RAY_COSP1),
            t(RADMC_TABLE_RAY_COSP2),
            t(RADMC_TABLE_RAY_EDGES)};
    }

    LineData lines() const {
        auto t = [&](int id) { return table[id].view(); };
        return {t(RADMC_TABLE_LINE_ENERGY),
            t(RADMC_TABLE_LINE_GDEG),
            t(RADMC_TABLE_LINE_PART_TEMP),
            t(RADMC_TABLE_LINE_PART_FUNC),
            itable[RADMC_ITABLE_LINE_SPECIES].view(),
            itable[RADMC_ITABLE_LINE_LEVSUB].view()};
    }

    EmissionDb emission() const {
        return {table[RADMC_TABLE_DB_TEMP].view(),
            table[RADMC_TABLE_DB_ENERTEMP].view(),
            table[RADMC_TABLE_DB_LOGENERTEMP].view(),
            table[RADMC_TABLE_DB_CUMULNORM].view()};
    }
    Stars stars() const {
        auto        t   = [&](int id) { return table[id].view(); };
        const auto &sph = itable[RADMC_ITABLE_STAR_SPHERE].view();
        return {t(RADMC_TABLE_STAR_POS),
            t(RADMC_TABLE_STAR_R),
            t(RADMC_TABLE_STAR_FRACLUM),
            t(RADMC_TABLE_STAR_LUMCUM),
            t(RADMC_TABLE_STAR_SPEC_CUM),
            t(RADMC_TABLE_CONTSPH),
            itable[RADMC_ITABLE_STAR_CELL].view(),
            sph.a && sph(0) != 0,
            t(RADMC_TABLE_ILLUM_COSTHETA),
            t(RADMC_TABLE_ILLUM_PHI),
            t(RADMC_TABLE_ILLUM_FLUXTOT),
            t(RADMC_TABLE_ILLUM_SPEC_CUM)};
    }
    // The monochromatic Monte Carlo's model at frequency inu, with its
    // energies and source shares (mono_setup) in lumcum, estar
    Mono mono(int       inu,
        const double   *lum,
        double          starlum,
        double          therm,
        long long       nphot,
        bool            weighted,
        bool            mirror,
        Buffer<double> &lumcum,
        Buffer<double> &estar) const {
        Mono m{grid,
            stars(),
            spheres(),
            field[RADMC_FIELD_RHO_DUST].host(),
            field[RADMC_FIELD_VOLUME].host(),
            table[RADMC_TABLE_MC_KAPPA_A].view(),
            table[RADMC_TABLE_SCAT_KAPPA_S].view(),
            table[RADMC_TABLE_MC_THERMEMIS_CUM].view(),
            itable[RADMC_ITABLE_CELLINDEX].view(),
            {}};
        m.inu = inu, m.weighted = weighted, m.mirror = mirror;
        m.tree = tree, m.has_tree = has_tree;
        m.kappa_g = table[RADMC_TABLE_MC_KAPPA_G].view();
        m.pol     = {scat(),
            table[RADMC_TABLE_SCAT_THETAI].view(),
            table[RADMC_TABLE_POL_PHI].view()};
        if (grid.coord >= 100) m.faces = spher_faces();
        lumcum              = Buffer<double>(m.stars.n() + m.stars.nill() + 1);
        estar               = Buffer<double>(m.stars.n() + m.stars.nill() + 1);
        auto t              = [&](int id) { return table[id].view(); };
        m.src               = {t(RADMC_TABLE_HEATSOURCE_CUM),
            t(RADMC_TABLE_EXTLUM_CUM),
            t(RADMC_TABLE_STELLARSRC_LUMCUM),
            t(RADMC_TABLE_STELLARSRC_DENS),
            t(RADMC_TABLE_STELLARSRC_TEMPLUM),
            t(RADMC_TABLE_STELLARSRC_SPECCUM),
            t(RADMC_TABLE_BC_LUMCUM),
            t(RADMC_TABLE_BC_CUMSPEC),
            t(RADMC_TABLE_BC_EPS)};
        // starlumtot, extlumtot, heatsourcelumtot, stellarsrclumtot,
        // mc_bc_lumall; emisquanttot 0 (quantum heating stops Fortran)
        const double src[5] = {therm, 0, total(1), total(3), total(4)};
        mono_setup(m, lum, starlum, src, nphot, lumcum.data(), estar.data());
        return m;
    }
    // RADMC_TABLE_SOURCE_TOTALS(i), 0 if absent
    double total(std::size_t i) const {
        const auto t = table[RADMC_TABLE_SOURCE_TOTALS].view();
        return i < t.n0 ? t(i) : 0;
    }
    // The thermal Monte Carlo's model, with its photon energies (as
    // mono_setup, heat sources for the dust's emission) in lumcum, estar
    Thermal thermal(const double *lum,
        double                    starlum,
        long long                 nphot,
        bool                      weighted,
        bool                      mirror,
        Buffer<double>           &lumcum,
        Buffer<double>           &estar) const {
        return {mono(0,
                    lum,
                    starlum,
                    total(2),
                    nphot,
                    weighted,
                    mirror,
                    lumcum,
                    estar),
            emission()};
    }
    // The modified random walk in t, of parameters p (as run_thermal's mrw),
    // with its per-cell state (3, ncells)
    void mrw(Thermal &t, const double *p, double *state) const {
        t.mrw = {true,
            int(p[0]),
            p[1],
            p[2],
            p[3],
            p[4],
            p[5],
            table[RADMC_TABLE_MRW_TEMP].view(),
            table[RADMC_TABLE_MRW_KAPPA_PLANCK].view(),
            table[RADMC_TABLE_MRW_FREQ].view(),
            state};
    }
    // The thermal emission of aligned grains in m (alignment_mode > 0)
    void align(Mono &m) const {
        m.aligned  = true;
        m.align    = {table[RADMC_TABLE_ALIGN_MU].view(),
            table[RADMC_TABLE_ALIGN_ORTH].view(),
            table[RADMC_TABLE_ALIGN_PARA].view(),
            table[RADMC_TABLE_ALIGN_OPCUMUL].view(),
            int(m.kappa_a.n0)};
        m.aligndir = field[RADMC_FIELD_GRAINALIGN_DIR].host();
        m.aligneff = field[RADMC_FIELD_GRAINALIGN_EFF].host();
    }
    ScatTable scat() const {
        return {table[RADMC_TABLE_SCAT_MUI].view(),
            table[RADMC_TABLE_SCAT_ZMATRIX].view(),
            table[RADMC_TABLE_SCAT_ZCUMUL].view(),
            table[RADMC_TABLE_SCAT_KAPPA_S].view()};
    }
};

Model &model();

} // namespace radmc
