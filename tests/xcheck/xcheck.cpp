// The engine's side of the Fortran cross-checks (xcheck_*.f90).
#include "model.hpp"
#include <vector>

using radmc::model;

namespace {

// Node of each cell of the oct-tree
int node_of(int id) {
    static std::vector<int> node;
    if (node.empty()) {
        node.resize(model().cell.size(), -1);
        for (std::size_t k = 0; k < model().cell.size(); ++k)
            if (model().cell.data()[k] >= 0) node[model().cell.data()[k]] = k;
    }
    return node[id];
}

} // namespace

extern "C" int xcheck_locate(double x, double y, double z) {
    return model().has_tree ? model().tree.locate(x, y, z)
                            : model().grid.locate(x, y, z);
}

extern "C" double xcheck_volume(int id) {
    return model().has_tree ? model().tree.volume(node_of(id))
                            : model().grid.volume(id);
}

extern "C" void xcheck_bounds(int id, double lo[3], double hi[3]) {
    model().tree.bounds(node_of(id), lo, hi);
}

// Checks the neighbour of every face of every leaf: a point just across the
// face must lie in the neighbour node, and descend from it to the same leaf
// as from the top of the tree; no neighbour means it is outside the grid.
// Returns the number of faces that fail.
extern "C" int xcheck_neighbors() {
    const radmc::Octree      &t   = model().tree;
    const radmc::RegularGrid &g   = t.base;
    int                       bad = 0;
    for (int k = 0; k < int(model().child0.size()); ++k) {
        if (t.child0[k] >= 0) continue;
        double lo[3], hi[3];
        t.bounds(k, lo, hi);
        for (int d = 0; d < 3; ++d) {
            if (!t.active[d]) continue;
            for (int up = 0; up < 2; ++up) {
                double p[3], a = g.xi[d][0], b = g.xi[d][g.n[d]];
                for (int e = 0; e < 3; ++e) p[e] = 0.5 * (lo[e] + hi[e]);
                p[d] = up ? hi[d] + 1e-6 * (hi[d] - lo[d])
                          : lo[d] - 1e-6 * (hi[d] - lo[d]);
                if (g.cyclic[d] && p[d] > b) p[d] -= b - a;
                if (g.cyclic[d] && p[d] < a) p[d] += b - a;
                int base = g.locate_coords(p);
                int leaf = base < 0 ? -1 : t.descend(base, p);
                int n    = t.nbr[6 * k + 2 * d + up];
                if (n < 0) {
                    bad += leaf >= 0;
                    continue;
                }
                double nlo[3], nhi[3];
                t.bounds(n, nlo, nhi);
                bool in = t.level[n] <= t.level[k];
                for (int e = 0; e < 3; ++e)
                    in = in && nlo[e] < p[e] && p[e] <= nhi[e];
                bad += !in || t.descend(n, p) != leaf;
            }
        }
    }
    return bad;
}

extern "C" double xcheck_value(int f, int cell, int comp) {
    return model().field[f].host()(cell, comp);
}

// 1 if the engine reads field f in place, from the array a
extern "C" int xcheck_in_place(int f, const double *a) {
    return model().field[f].host().data == a;
}

// Number of values of field f whose device copy differs from the host
// array, -1 without a GPU
extern "C" int xcheck_device(int f) {
#ifdef RADMC_CUDA
    radmc::Field<double> &x = model().field[f];
    std::size_t           n = x.ncells() * x.host().ncomp;
    std::vector<double>   d(n);
    RADMC_CUDA_CHECK(cudaMemcpy(d.data(),
        x.device().data,
        n * sizeof(double),
        cudaMemcpyDeviceToHost));
    int bad = 0;
    for (std::size_t i = 0; i < n; ++i) bad += d[i] != x.host().data[i];
    return bad;
#else
    return f < 0 ? f : -1;
#endif
}

extern "C" int xcheck_uploads(int f) {
#ifdef RADMC_CUDA
    return model().field[f].uploads();
#else
    return f < 0 ? f : -1;
#endif
}

extern "C" double xcheck_kappa(double nu, int s, int abs, int sca, int g) {
    return model().dust.kappa(nu, s, abs, sca, g);
}

extern "C" double xcheck_table(int id, long long i, long long j) {
    return model().table[id].view()(i, j);
}

extern "C" int xcheck_itable(int id, long long i) {
    return model().itable[id].view()(i);
}

// n0 (dim 0) or n1 (dim 1) of table id, an integer table if is_int
extern "C" long long xcheck_table_size(int id, int is_int, int dim) {
    if (is_int) return dim ? model().itable[id].n1 : model().itable[id].n0;
    return dim ? model().table[id].n1 : model().table[id].n0;
}

extern "C" double xcheck_temp_energy(double ener, int s) {
    return model().emission().temp_energy(ener, s);
}

extern "C" double
xcheck_temp_coupled(const double *rho, double entotal, double vol) {
    return model().emission().temp_coupled(rho, entotal, vol);
}

extern "C" void xcheck_ray_step(double pos[3],
    double                             dir[3],
    int                               *cell,
    double                             dsend,
    double                            *ds,
    int                               *icross,
    int                               *stuck,
    int                               *sphere) {
    radmc::RayState r{
        {pos[0], pos[1], pos[2]},
        {dir[0], dir[1], dir[2]},
        *cell
    };
    const radmc::Model &m = model();
    radmc::RayStep      s;
    if (m.grid.coord >= 100)
        s = m.has_tree ? radmc::next_crossing_spher(m.tree,
                             m.spher_faces(),
                             r,
                             dsend,
                             m.spheres())
                       : radmc::next_crossing_spher(m.grid,
                             m.spher_faces(),
                             r,
                             dsend,
                             m.spheres());
    else
        s = m.has_tree
                ? radmc::next_crossing_cart(m.tree, r, dsend, m.spheres())
                : radmc::next_crossing_cart(m.grid, r, dsend, m.spheres());
    for (int d = 0; d < 3; ++d) pos[d] = r.pos[d], dir[d] = r.dir[d];
    *cell   = r.cell;
    *ds     = s.ds;
    *icross = s.icross;
    *stuck  = s.nudges > radmc::max_corner_nudges;
    *sphere = s.sphere;
}

extern "C" void xcheck_sphere_crossing(const double p[3],
    const double                                    u[3],
    const double                                    c[3],
    double                                          rs,
    double                                          ds_end,
    int                                             mirror,
    double                                         *ds,
    int                                            *hit) {
    const radmc::SphereHit h =
        radmc::sphere_crossing(p, u, c, rs, ds_end, mirror != 0);
    *ds  = h.ds;
    *hit = h.hit;
}

// Sampling primitives, on recorded random numbers u: each returns how many
// it used
struct Replay {
    const double *u;
    int           n = 0;
    double        uniform() { return u[n++]; }
};

extern "C" int xcheck_random_dir(const double *u, double d[3]) {
    Replay r{u};
    radmc::random_dir(r, d);
    return r.n;
}

extern "C" void xcheck_rotate_vec(double v[3], const double d[3]) {
    radmc::rotate_vec(v, d);
}

extern "C" int xcheck_random_pos(const double *u, int cell, double x[3]) {
    const radmc::Model &m = model();
    double              lo[3], hi[3];
    if (m.has_tree) m.tree.bounds(node_of(cell), lo, hi);
    else radmc::RegularNodes{m.grid}.bounds(cell, lo, hi);
    Replay r{u};
    radmc::random_pos_in_cell(r, m.grid.coord, lo, hi, x);
    return r.n;
}

extern "C" int xcheck_hg_dir(const double *u, double g, double d[3]) {
    Replay r{u};
    radmc::hg_random_dir(r, g, d);
    return r.n;
}

extern "C" double xcheck_hg_phase(double g, double mu) {
    return radmc::hg_phasefunc(g, mu);
}

extern "C" int xcheck_aniso_dir(const double *u, int inu, int s, double d[3]) {
    Replay r{u};
    return model().scat().random_dir(r, inu, s, d) ? r.n : -1;
}

extern "C" double xcheck_aniso_phase(int inu, int s, double mu) {
    return model().scat().phasefunc(inu, s, mu);
}

extern "C" int xcheck_pick_freq(const double *u,
    const double                             *temp,
    const double                             *enerpart,
    int                                       interpolate,
    int                                      *inu) {
    Replay      r{u};
    const auto &db = model().emission();
    const int   s  = db.pick_spec(r, [&](int k) { return enerpart[k]; });
    *inu           = s < 0 ? -1 : db.pick_freq(r, s, temp[s], interpolate != 0);
    return r.n;
}

// Stellar launch, then (freq) its frequency; x, d, cell (1-based, 0
// outside), star (1-based); ok 0 where Fortran stops. Returns the draws used.
extern "C" int xcheck_emit_star(const double *u,
    int                                       sphere,
    int                                       weighted,
    int                                       mirror,
    double                                   *x,
    double                                   *d,
    int                                      *cell,
    int                                      *star,
    int                                      *inu,
    int                                      *ok) {
    Replay       r{u};
    radmc::Stars s = model().stars();
    s.sphere       = sphere != 0;
    radmc::Launch l{};
    *ok = radmc::emit_star(r, s, mirror != 0, weighted != 0, l);
    if (!*ok) return r.n;
    for (int e = 0; e < 3; ++e) x[e] = l.x[e], d[e] = l.d[e];
    *cell = l.cell + 1, *star = l.star + 1;
    *inu = radmc::star_freq(r, s, l.star) + 1;
    return r.n;
}

// The monochromatic Monte Carlo at frequency inu on Fortran's ran2 numbers:
// one slot, so the photons go one after the other as in Fortran on one
// thread: ran2() gives them, reseed() restarts ran2 per frequency. Adds
// to meanint[inu + ld * cell]; returns the photons not launched.
struct FortranRng {
    double (*ran2)();
    double uniform() { return ran2(); }
};
extern "C" long long xcheck_mono_run(int inu,
    long long                            nphot,
    const double                        *lum,
    double                               starlum,
    double                               therm,
    double                               maxtauabs,
    int                                  maxscat,
    int                                  selfirst,
    int                                  sellast,
    int                                  scatmode,
    int                                  nphi,
    int                                  weighted,
    int                                  mirror,
    int                                  aligned,
    const double                        *obs,
    long long                           *nevents,
    double                              *meanint,
    long long                            ld,
    long long                            ldq,
    double (*ran2)(),
    void (*reseed)()) {
    const radmc::Model   &md = model();
    radmc::Buffer<double> lumcum, estar;
    radmc::Mono           m = md.mono(inu,
        lum,
        starlum,
        therm,
        nphot,
        weighted != 0,
        mirror != 0,
        lumcum,
        estar);
    m.rellimit              = std::exp(-maxtauabs);
    m.maxscat               = maxscat;
    m.sel[0] = selfirst, m.sel[1] = sellast;
    m.scatmode             = scatmode;
    m.nphi                 = nphi;
    std::uint64_t nfail[2] = {0, 0}; // failures, events
    m.fail = nfail, m.events = nfail + 1, m.scatsrc = obs != nullptr;
    for (int e = 0; obs && e < 3; ++e)
        m.obs[e] = obs[e], m.sobs[e] = obs[3 + e];
    if (aligned) md.align(m);
    const std::size_t     n  = md.field[RADMC_FIELD_VOLUME].ncells();
    const int             nq = m.scatsrc && scatmode >= 4 ? 4 * (nphi + 1) : 1;
    radmc::Buffer<double> j(n * nq);
    for (std::size_t c = 0; c < n * nq; ++c) j.data()[c] = 0;
    auto rng = [ran2, reseed](std::uint64_t id) {
        if (id == 0) reseed();
        return FortranRng{ran2};
    };
    const long long ns = radmc::mono_run<radmc::Host, FortranRng>(radmc::Host{},
        m,
        nphot,
        rng,
        radmc::Tally{j.data(), nullptr, 0, n},
        1,
        1 << 30);
    for (std::size_t c = 0; c < n; ++c)
        for (int k = 0; k < nq; ++k)
            meanint[inu + ld * c + ldq * k] += j.data()[c + n * k];
    *nevents = (long long)nfail[1];
    return ns + (long long)nfail[0];
}

// The thermal Monte Carlo on Fortran's ran2 numbers, one slot: adds to
// cumulener and integerspec; returns the photons not launched
extern "C" long long xcheck_thermal_run(long long nphot,
    const double                                 *lum,
    double                                        starlum,
    int                                           weighted,
    int                                           mirror,
    int                                           interpolate,
    int                                           coupled,
    int                                           scatmode,
    const double                                 *mrw,
    double                                       *cumulener,
    double                                       *integerspec,
    double                                       *photcount,
    double (*ran2)(),
    void (*reseed)()) {
    const radmc::Model   &md = model();
    radmc::Buffer<double> lumcum, estar;
    radmc::Thermal        t = md.thermal(lum,
        starlum,
        nphot,
        weighted != 0,
        mirror != 0,
        lumcum,
        estar);
    const std::size_t n  = md.field[RADMC_FIELD_VOLUME].ncells() * t.m.nspec(),
                      nf = t.m.kappa_a.n0;
    radmc::Buffer<double>        e(n);
    radmc::Buffer<std::uint64_t> spec(nf + 1);
    for (std::size_t i = 0; i < n; ++i) e.data()[i] = 0;
    for (std::size_t i = 0; i <= nf; ++i) spec.data()[i] = 0;
    t.interpolate                   = interpolate != 0;
    t.coupled                       = coupled != 0;
    t.cumen                         = e.data();
    t.spec                          = spec.data();
    t.m.fail                        = spec.data() + nf;
    t.m.scatmode                    = scatmode;
    const std::size_t            nc = md.field[RADMC_FIELD_VOLUME].ncells();
    radmc::Buffer<std::uint64_t> vis(2 * nc); // last, visits
    for (std::size_t i = 0; i < 2 * nc; ++i) vis.data()[i] = 0;
    if (photcount) t.last = vis.data(), t.visits = vis.data() + nc;
    radmc::Buffer<double> ms(3 * md.field[RADMC_FIELD_VOLUME].ncells());
    for (std::size_t i = 0; i < ms.size(); ++i) ms.data()[i] = 0;
    if (mrw) md.mrw(t, mrw, ms.data());
    auto rng = [ran2, reseed](std::uint64_t id) {
        if (id == 0) reseed();
        return FortranRng{ran2};
    };
    const long long ns =
        radmc::run_photons<radmc::Host, FortranRng>(radmc::Host{},
            radmc::ThermalKernel{t},
            nphot,
            rng,
            1,
            1 << 30);
    if (mrw) {
        std::size_t k = 0;
        for (std::size_t i = 2; i < ms.size(); i += 3) k += ms.data()[i] != 0;
        std::printf(" cells that used the random walk: %zu\n", k);
        std::fflush(stdout);
    }
    for (std::size_t i = 0; i < n; ++i) cumulener[i] += e.data()[i];
    for (std::size_t i = 0; i < nf; ++i) integerspec[i] += spec.data()[i];
    for (std::size_t c = 0; photcount && c < nc; ++c)
        photcount[c] += double(vis.data()[nc + c]);
    return ns + spec.data()[nf];
}

// The first-order formal solution of one ray (formal_trace) at the
// frequencies freq[nfreq], inu0..inu1 1-based; scat(nsrc, ncells) the
// scattering source (nsrc 0: no scattering). Returns celldxmin; stuck 1
// where Fortran loops forever.
extern "C" double xcheck_formal_trace(const double pos[3],
    const double                                   dir[3],
    double                                         distance,
    int                                            nfreq,
    const double                                  *freq,
    int                                            inu0,
    int                                            inu1,
    const double                                  *scat,
    int                                            nsrc,
    double                                        *intensity,
    int                                           *stuck,
    int                                            nstokes,
    const double                                  *align) {
    const radmc::Model &m   = model();
    const auto          rho = m.field[RADMC_FIELD_RHO_DUST].host();
    const int           ns  = rho.ncomp;
    std::vector<double> ka(nfreq * ns), ks(nfreq * ns);
    for (int s = 0; s < ns; ++s)
        for (int i = 0; i < nfreq; ++i) {
            ka[i + nfreq * s] = m.dust.kappa(freq[i], s, true, false, false);
            ks[i + nfreq * s] =
                nsrc ? m.dust.kappa(freq[i], s, false, true, false) : 0;
        }
    const std::size_t nf = nfreq, nsp = ns;
    radmc::Formal     f{
        m.grid,
        m.tree,
        m.has_tree,
        freq,
        rho,
        m.field[RADMC_FIELD_T_DUST].host(),
        {ka.data(), nf, nsp},
        {ks.data(), nf, nsp}
    };
    f.ns = nstokes, f.nfr = nf;
    f.scat_nc = m.field[RADMC_FIELD_RHO_DUST].ncells();
    if (nsrc) f.scatsrc = {scat, std::size_t(nsrc), f.scat_nc * nstokes};
    if (m.table[RADMC_TABLE_CAM_ALIGN_MU].view().n0) { // align
        f.aligned = true;
        f.amu     = m.table[RADMC_TABLE_CAM_ALIGN_MU].view();
        f.aorth   = m.table[RADMC_TABLE_CAM_ALIGN_ORTH].view();
        f.apara   = m.table[RADMC_TABLE_CAM_ALIGN_PARA].view();
        f.adir    = m.field[RADMC_FIELD_GRAINALIGN_DIR].host();
        f.aeff    = m.field[RADMC_FIELD_GRAINALIGN_EFF].host();
        for (int d = 0; d < 3; ++d)
            f.odir[d] = align[d], f.osvec[d] = align[3 + d];
    }
    bool         s  = false;
    const double dx = radmc::formal_trace(f,
        pos,
        dir,
        distance,
        inu0 - 1,
        inu1 - 1,
        intensity,
        &s);
    *stuck          = s;
    return dx;
}

extern "C" double xcheck_voigt_value(double x, double y) {
    return radmc::voigt_humlicek(x, y);
}
