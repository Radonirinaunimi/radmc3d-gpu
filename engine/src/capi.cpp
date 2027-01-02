#include "model.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fcntl.h>
#include <radmc/philox.hpp>
#include <radmc_engine.h>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unistd.h>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef RADMC_MPI
#include <mpi.h>
#endif

namespace {

int         backend_in_use = RADMC_BACKEND_CPU; // set by radmc_engine_init
long long   countwrite     = 0;                 // radmc_engine_set_countwrite
int         local_rank     = 0; // MPI rank on this node: picks the GPU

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
    if (local_rank) RADMC_CUDA_CHECK(cudaSetDevice(local_rank % n));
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

radmc::Model &radmc::model() {
    static Model m;
    return m;
}

extern "C" int radmc_engine_set_regular_grid(int coord,
    const int                                    n[3],
    const int                                    cyclic[3],
    const double                                *xi0,
    const double                                *xi1,
    const double                                *xi2) {
    try {
        radmc::Model &m     = radmc::model();
        const double *xi[3] = {xi0, xi1, xi2};
        m.grid.coord        = coord;
        m.has_tree          = false;
        for (int d = 0; d < 3; ++d) {
            m.xi[d] = radmc::Buffer<double>(n[d] + 1);
            std::memcpy(m.xi[d].data(), xi[d], (n[d] + 1) * sizeof(double));
            m.grid.n[d]      = n[d];
            m.grid.cyclic[d] = cyclic[d] != 0;
            m.grid.xi[d]     = m.xi[d].data();
        }
        return 0;
    } catch (const std::exception &) { return 1; }
}

extern "C" int radmc_engine_set_octree(int nnodes,
    const int                              active[3],
    const int                             *child0,
    const int                             *cell,
    const int                             *level,
    const int                             *ixyzf,
    const int                             *nbr) {
    try {
        radmc::Model &m    = radmc::model();
        auto          copy = [](radmc::Buffer<int> &b, const int *a, int n) {
            b = radmc::Buffer<int>(n);
            std::memcpy(b.data(), a, n * sizeof(int));
            return b.data();
        };
        m.tree.base   = m.grid;
        m.tree.child0 = copy(m.child0, child0, nnodes);
        m.tree.cell   = copy(m.cell, cell, nnodes);
        m.tree.level  = copy(m.level, level, nnodes);
        m.tree.ixyzf  = copy(m.ixyzf, ixyzf, 3 * nnodes);
        m.tree.nbr    = copy(m.nbr, nbr, 6 * nnodes);
        int ncells    = 0;
        for (int k = 0; k < nnodes; ++k) ncells += cell[k] >= 0;
        m.node = radmc::Buffer<int>(ncells);
        for (int k = 0; k < nnodes; ++k)
            if (cell[k] >= 0) m.node.data()[cell[k]] = k;
        m.tree.node = m.node.data();
        for (int d = 0; d < 3; ++d) m.tree.active[d] = active[d] != 0;
        m.has_tree = true;
        return 0;
    } catch (const std::exception &) { return 1; }
}

extern "C" int radmc_engine_has_userdef_levelpop() {
#ifdef RADMC_USERDEF_DEVICE_HEADER
    return 1;
#else
    return 0;
#endif
}

extern "C" int radmc_engine_set_field(int field,
    const double                         *a,
    long long                             ncells,
    int                                   ncomp) {
    if (field < 0 || field >= RADMC_NFIELDS || !a || ncells < 0 || ncomp < 1)
        return 1;
    radmc::model().field[field].set(a, ncells, ncomp);
    return 0;
}

extern "C" int radmc_engine_set_dust_opacity(int nspec,
    int                                          nfreq,
    const double                                *freq,
    const double                                *kabs,
    const double                                *ksca,
    const double                                *g,
    const int                                   *nown,
    const double                                *ofreq,
    const double                                *okabs,
    const double                                *oksca,
    const double                                *og) {
    try {
        radmc::Model &m    = radmc::model();
        auto          copy = [](auto &b, const auto *a, std::size_t n) {
            using T = std::remove_cvref_t<decltype(*a)>;
            b       = radmc::Buffer<T>(n);
            if (n) std::memcpy(b.data(), a, n * sizeof(T));
            return b.data();
        };
        int no = 0;
        m.own0 = radmc::Buffer<int>(nspec);
        for (int s = 0; s < nspec; ++s) {
            m.own0.data()[s]  = no;
            no               += nown[s];
        }
        std::size_t nt = std::size_t(nfreq) * nspec;
        m.dust         = {nspec,
            nfreq,
            copy(m.freq, freq, nfreq),
            copy(m.kabs, kabs, nt),
            copy(m.ksca, ksca, nt),
            copy(m.g, g, nt),
            m.own0.data(),
            copy(m.nown, nown, nspec),
            copy(m.ofreq, ofreq, no),
            copy(m.okabs, okabs, no),
            copy(m.oksca, oksca, no),
            copy(m.og, og, no)};
        return 0;
    } catch (const std::exception &) { return 1; }
}

namespace {

template <class T>
int set_table(radmc::Table<T> *t,
    int                        nt,
    int                        id,
    const T                   *a,
    long long                  n0,
    long long                  n1) {
    const long long n = n0 * n1;
    if (id < 0 || id >= nt || n0 < 0 || n1 < 0 || (n > 0 && !a)) return 1;
    try {
        t[id].data = radmc::Buffer<T>(n);
        if (n > 0) std::memcpy(t[id].data.data(), a, n * sizeof(T));
        t[id].n0 = n0;
        t[id].n1 = n1;
        return 0;
    } catch (const std::exception &) { return 1; }
}

} // namespace

extern "C" int
radmc_engine_set_table(int id, const double *a, long long n0, long long n1) {
    return set_table(radmc::model().table, RADMC_NTABLES, id, a, n0, n1);
}

extern "C" int
radmc_engine_set_itable(int id, const int *a, long long n0, long long n1) {
    return set_table(radmc::model().itable, RADMC_NITABLES, id, a, n0, n1);
}

extern "C" void radmc_engine_set_countwrite(long long n) { countwrite = n; }

extern "C" void radmc_engine_mpi_start(int *rank, int *size) {
    *rank = local_rank; // 0 without MPI
    *size = 1;
#ifdef RADMC_MPI
    int started = 0, level = 0;
    MPI_Initialized(&started);
    // MPI is called from the main thread only, OpenMP threads may run
    if (!started)
        MPI_Init_thread(nullptr, nullptr, MPI_THREAD_FUNNELED, &level);
    MPI_Comm_rank(MPI_COMM_WORLD, rank);
    MPI_Comm_size(MPI_COMM_WORLD, size);
    MPI_Comm node;
    MPI_Comm_split_type(MPI_COMM_WORLD,
        MPI_COMM_TYPE_SHARED,
        0,
        MPI_INFO_NULL,
        &node);
    MPI_Comm_rank(node, &local_rank);
    MPI_Comm_free(&node);
#endif
}

extern "C" void radmc_engine_reset() { radmc::model() = radmc::Model{}; }

extern "C" int  radmc_engine_stdout(const char *path) {
    static int screen = -1;
    std::fflush(stdout);
    if (screen < 0) screen = dup(1);
    int fd = *path ? open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644) : screen;
    if (screen < 0 || fd < 0 || dup2(fd, 1) < 0) return 1;
    if (fd != screen) close(fd);
    return 0;
}

extern "C" void radmc_engine_mpi_stop() {
#ifdef RADMC_MPI
    int started = 0, ended = 0;
    MPI_Initialized(&started);
    MPI_Finalized(&ended);
    if (started && !ended) MPI_Finalize();
#endif
}

extern "C" int radmc_engine_init(int abi, int backend, char *msg, int len) {
    int         status = 1;
    std::string text;
    try {
        if (abi != RADMC_ENGINE_ABI)
            throw std::runtime_error("engine interface version " +
                                     std::to_string(abi) +
                                     " requested, but the engine has " +
                                     std::to_string(RADMC_ENGINE_ABI));
        text           = describe(backend);
        backend_in_use = backend;
        status         = 0;
    } catch (const std::exception &e) { text = e.what(); }
    std::snprintf(msg, len, "%s", text.c_str());
    return status;
}

namespace {

#ifdef RADMC_CUDA
// Device copies of the tables a Mono reads, kept while it runs
struct DeviceCopies {
    std::vector<radmc::Buffer<double, radmc::Space::Device>> d;
    std::vector<radmc::Buffer<int, radmc::Space::Device>>    i;
    template <class T> const T *copy(const T *a, std::size_t n) {
        if (!a || !n) return nullptr;
        auto &v = [this]() -> auto & {
            if constexpr (std::is_same_v<T, int>) return i;
            else return d;
        }();
        v.emplace_back(n);
        RADMC_CUDA_CHECK(cudaMemcpy(v.back().data(),
            a,
            n * sizeof(T),
            cudaMemcpyHostToDevice));
        return v.back().data();
    }
    template <class T> void copy(radmc::TableView<T> &t) {
        t.a = copy(t.a, t.n0 * t.n1);
    }
};

// The grid and oct-tree on the device (tree: if has_tree)
void on_device(radmc::RegularGrid &g,
    radmc::Octree                 &t,
    bool                           has_tree,
    const radmc::Model            &md,
    DeviceCopies                  &dc) {
    for (int d = 0; d < 3; ++d) g.xi[d] = dc.copy(g.xi[d], g.n[d] + 1);
    if (!has_tree) return;
    const std::size_t nn = md.child0.size(), nc = md.node.size();
    t.base   = g;
    t.child0 = dc.copy(t.child0, nn), t.cell = dc.copy(t.cell, nn);
    t.level = dc.copy(t.level, nn), t.ixyzf = dc.copy(t.ixyzf, 3 * nn);
    t.nbr = dc.copy(t.nbr, 6 * nn), t.node = dc.copy(t.node, nc);
}

// f with device pointers: the fields' cached copies, the rest copied now
radmc::Formal on_device(radmc::Formal f,
    radmc::Model                     &md,
    DeviceCopies                     &dc,
    std::size_t                       nfreq) {
    on_device(f.grid, f.tree, f.has_tree, md, dc);
    f.freq = dc.copy(f.freq, nfreq);
    for (auto *t : {&f.kappa_a,
             &f.kappa_s,
             &f.scatsrc,
             &f.faces.sintsq1,
             &f.faces.sintsq2,
             &f.faces.costsq1,
             &f.faces.costsq2,
             &f.faces.sinp1,
             &f.faces.sinp2,
             &f.faces.cosp1,
             &f.faces.cosp2,
             &f.faces.edges,
             &f.amu,
             &f.aorth,
             &f.apara,
             &f.vsnu,
             &f.vanu,
             &f.vline,
             &f.spheres.s,
             &f.starlight})
        dc.copy(*t);
    dc.copy(f.corners);
    dc.copy(f.spheres.idx);
    if (f.aligned) {
        f.adir = md.field[RADMC_FIELD_GRAINALIGN_DIR].device();
        f.aeff = md.field[RADMC_FIELD_GRAINALIGN_EFF].device();
    }
    if (f.nspec()) {
        f.rho  = md.field[RADMC_FIELD_RHO_DUST].device();
        f.temp = md.field[RADMC_FIELD_T_DUST].device();
    }
    if (f.calp.data) {
        f.csrc = md.field[RADMC_FIELD_CELL_SRC].device();
        f.calp = md.field[RADMC_FIELD_CELL_ALP].device();
    }
    if (f.ff) {
        f.ne = md.field[RADMC_FIELD_N_ELECTRON].device();
        f.ni = md.field[RADMC_FIELD_N_ION].device();
    }
    if (f.ff || f.lines) f.tgas = md.field[RADMC_FIELD_T_GAS].device();
    if (f.lines) {
        for (auto *t : {&f.ld.energy,
                 &f.ld.gdeg,
                 &f.ld.ptemp,
                 &f.ld.pfunc,
                 &f.nu0,
                 &f.aud,
                 &f.umass,
                 &f.lleup,
                 &f.lledown,
                 &f.llgup,
                 &f.llgdown})
            dc.copy(*t);
        for (auto *t :
            {&f.ld.species, &f.ld.levsub, &f.active, &f.levelup, &f.leveldown})
            dc.copy(*t);
        f.vel = md.field[RADMC_FIELD_GAS_VELOCITY].device();
        if (f.turb.data) f.turb = md.field[RADMC_FIELD_MICROTURB].device();
        if (f.levelpop.data)
            f.levelpop = md.field[RADMC_FIELD_LEVELPOP].device();
        if (f.ndens.data) f.ndens = md.field[RADMC_FIELD_N_MOLEC].device();
        if (f.maser.data) f.maser = md.field[RADMC_FIELD_NLTE_MASER].device();
        if (f.lorentz.data)
            f.lorentz = md.field[RADMC_FIELD_LORENTZ_DELTA].device();
    }
    return f;
}

// m with device pointers: the fields' cached copies, the rest copied now
radmc::Mono on_device(radmc::Mono m, radmc::Model &md, DeviceCopies &dc) {
    on_device(m.grid, m.tree, m.has_tree, md, dc);
    for (auto *t : {&m.kappa_g,
             &m.pol.t.mui,
             &m.pol.t.zmatrix,
             &m.pol.t.zcumul,
             &m.pol.t.kappa_s,
             &m.pol.thetai,
             &m.pol.phi,
             &m.align.mu,
             &m.align.orth,
             &m.align.para,
             &m.align.opcumul,
             &m.stars.pos,
             &m.stars.r,
             &m.stars.fraclum,
             &m.stars.lumcum,
             &m.stars.spec_cum,
             &m.stars.contsph,
             &m.stars.ill_cost,
             &m.stars.ill_phi,
             &m.stars.ill_flux,
             &m.stars.ill_spec,
             &m.spheres.s,
             &m.kappa_a,
             &m.kappa_s,
             &m.thermcum,
             &m.estar,
             &m.src.heatcum,
             &m.src.extcum,
             &m.src.ssrc_cum,
             &m.src.ssrc_dens,
             &m.src.ssrc_lum,
             &m.src.ssrc_spec,
             &m.src.bc_cum,
             &m.src.bc_spec,
             &m.src.bc_eps})
        dc.copy(*t);
    dc.copy(m.stars.cell);
    dc.copy(m.spheres.idx);
    dc.copy(m.cellindex);
    for (auto *t : {&m.faces.sintsq1,
             &m.faces.sintsq2,
             &m.faces.costsq1,
             &m.faces.costsq2,
             &m.faces.sinp1,
             &m.faces.sinp2,
             &m.faces.cosp1,
             &m.faces.cosp2,
             &m.faces.edges})
        dc.copy(*t);
    m.rho = md.field[RADMC_FIELD_RHO_DUST].device();
    m.vol = md.field[RADMC_FIELD_VOLUME].device();
    if (m.aligned) {
        m.aligndir = md.field[RADMC_FIELD_GRAINALIGN_DIR].device();
        m.aligneff = md.field[RADMC_FIELD_GRAINALIGN_EFF].device();
    }
    return m;
}
#endif

} // namespace

extern "C" int radmc_engine_run_mono(int inu,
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
    int                                  seed,
    int                                  fixed,
    int                                  aligned,
    const double                        *obs,
    long long                           *nevents,
    double                              *meanint,
    long long                            ld,
    long long                            ldq,
    long long                           *nstop,
    char                                *msg,
    int                                  len) {
    try {
        radmc::Model         &md = radmc::model();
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
        const std::size_t n  = md.field[RADMC_FIELD_VOLUME].ncells();
        // Stokes components, for nphi + 1 azimuths
        const int         nq = m.scatsrc && scatmode >= 4 ? 4 * (nphi + 1) : 1;
        radmc::Buffer<double>        j(n * nq);
        radmc::Buffer<std::uint64_t> q(fixed ? n : 0);
        std::memset(j.data(), 0, n * nq * sizeof(double));
        if (fixed) std::memset(q.data(), 0, n * sizeof(std::uint64_t));
        radmc::Tally t{j.data(), q.data(), 0, n};
        if (fixed) {
            // Unit: the largest photon energy over the grid's diagonal,
            // times 2^-38 (a segment is shorter than the diagonal)
            double e = m.eall, l2 = 0;
            for (double x : m.esrc) e = std::max(e, x);
            for (int i = 0; i < m.stars.n() + m.stars.nill(); ++i)
                e = std::max(e, m.estar(i));
            // (plane-parallel: the active dimensions; x, y walls at 1e90)
            for (int d = m.grid.coord == 10 ? 2 : m.grid.coord == 20; d < 3;
                ++d) {
                const double w = m.grid.xi[d][m.grid.n[d]] - m.grid.xi[d][0];
                l2             = l2 + w * w;
            }
            if (m.grid.coord >= 100) // the diameter of the outer sphere
                l2 = 4 * m.grid.xi[0][m.grid.n[0]] * m.grid.xi[0][m.grid.n[0]];
            t.unit = e * std::sqrt(l2) * 0x1p-38;
        }
        const radmc::PhiloxIds rng{std::uint32_t(seed),
            std::uint64_t(inu) * std::uint64_t(nphot)};
        if (backend_in_use == RADMC_BACKEND_CUDA) {
#ifdef RADMC_CUDA
            DeviceCopies dc;
            radmc::Mono  dm = on_device(m, md, dc);
            radmc::Buffer<std::uint64_t, radmc::Space::Device> df(2);
            RADMC_CUDA_CHECK(cudaMemset(df.data(), 0, sizeof(nfail)));
            dm.fail = df.data(), dm.events = df.data() + 1;
            radmc::Buffer<double, radmc::Space::Device>        dj(n * nq);
            radmc::Buffer<std::uint64_t, radmc::Space::Device> dq(
                fixed ? n : 0);
            RADMC_CUDA_CHECK(cudaMemset(dj.data(), 0, n * nq * sizeof(double)));
            if (fixed)
                RADMC_CUDA_CHECK(
                    cudaMemset(dq.data(), 0, n * sizeof(std::uint64_t)));
            *nstop =
                radmc::mono_run<radmc::Cuda, radmc::PhotonRng>(radmc::Cuda{},
                    dm,
                    nphot,
                    rng,
                    radmc::Tally{dj.data(), dq.data(), t.unit, n},
                    1 << 18,
                    256,
                    countwrite);
            radmc::deep_copy(j, dj);
            if (fixed) radmc::deep_copy(q, dq);
            RADMC_CUDA_CHECK(cudaMemcpy(nfail,
                df.data(),
                sizeof(nfail),
                cudaMemcpyDeviceToHost));
#endif
        } else
            *nstop =
                radmc::mono_run<radmc::Host, radmc::PhotonRng>(radmc::Host{},
                    m,
                    nphot,
                    rng,
                    t,
                    4096,
                    64,
                    countwrite);
        *nevents = (long long)nfail[1];
        if (nfail[0])
            throw std::runtime_error("a photon where Fortran stops (scattering "
                                     "species, direction or polarization)");
        const radmc::CellView<double> vol = md.field[RADMC_FIELD_VOLUME].host();
        for (std::size_t c = 0; c < n; ++c) {
            if (fixed && q.data()[c] >> 62)
                throw std::runtime_error("fixed-point tally overflow: use "
                                         "fewer photons or tally_mode = float");
            meanint[inu + ld * c] +=
                fixed ? q.data()[c] * t.unit / (vol(c) * 12.566371)
                      : j.data()[c];
            for (int k = 1; k < nq; ++k)
                meanint[inu + ld * c + ldq * k] += j.data()[c + n * k];
        }
        return 0;
    } catch (const std::exception &e) {
        std::snprintf(msg, len, "%s", e.what());
        return 1;
    }
}

extern "C" int radmc_engine_run_thermal(long long nphot,
    const double                                 *lum,
    double                                        starlum,
    int                                           weighted,
    int                                           mirror,
    int                                           interpolate,
    int                                           coupled,
    int                                           scatmode,
    const double                                 *mrw,
    int                                           seed,
    double                                       *cumulener,
    double                                       *integerspec,
    double                                       *photcount,
    long long                                    *nstop,
    char                                         *msg,
    int                                           len) {
    try {
        radmc::Model                &md = radmc::model();
        radmc::Buffer<double>        lumcum, estar;
        radmc::Thermal               t  = md.thermal(lum,
            starlum,
            nphot,
            weighted != 0,
            mirror != 0,
            lumcum,
            estar);
        const std::size_t            n  = md.field[RADMC_FIELD_VOLUME].ncells();
        const int                    ns = t.m.nspec();
        const std::size_t            nf = t.m.kappa_a.n0;
        radmc::Buffer<double>        e(n * ns);
        radmc::Buffer<std::uint64_t> spec(nf + 1); // + temperature failures
        std::memset(e.data(), 0, n * ns * sizeof(double));
        std::memset(spec.data(), 0, (nf + 1) * sizeof(std::uint64_t));
        t.interpolate = interpolate != 0;
        t.coupled     = coupled != 0;
        t.cumen       = e.data();
        t.spec        = spec.data();
        t.m.fail      = spec.data() + nf;
        t.m.scatmode  = scatmode;
        radmc::Buffer<std::uint64_t> vis(photcount ? 2 * n : 0); // last, visits
        std::memset(vis.data(), 0, vis.size() * sizeof(std::uint64_t));
        if (photcount) t.last = vis.data(), t.visits = vis.data() + n;
        radmc::Buffer<double> ms(mrw ? 3 * n : 0);
        if (mrw) {
            std::memset(ms.data(), 0, ms.size() * sizeof(double));
            md.mrw(t, mrw, ms.data());
        }
        const radmc::PhiloxIds rng{std::uint32_t(seed), 0};
        if (backend_in_use == RADMC_BACKEND_CUDA) {
#ifdef RADMC_CUDA
            DeviceCopies   dc;
            radmc::Thermal d = t;
            d.m              = on_device(t.m, md, dc);
            for (auto *v : {&d.db.temp,
                     &d.db.enertemp,
                     &d.db.logenertemp,
                     &d.db.cumulnorm})
                dc.copy(*v);
            for (auto *v : {&d.mrw.temp, &d.mrw.kplanck, &d.mrw.freq})
                dc.copy(*v);
            radmc::Buffer<double, radmc::Space::Device> dms(ms.size());
            RADMC_CUDA_CHECK(
                cudaMemset(dms.data(), 0, ms.size() * sizeof(double)));
            d.mrw.state = dms.data();
            radmc::Buffer<double, radmc::Space::Device>        de(n * ns);
            radmc::Buffer<std::uint64_t, radmc::Space::Device> ds(nf + 1);
            RADMC_CUDA_CHECK(cudaMemset(de.data(), 0, n * ns * sizeof(double)));
            RADMC_CUDA_CHECK(
                cudaMemset(ds.data(), 0, (nf + 1) * sizeof(std::uint64_t)));
            d.cumen  = de.data();
            d.spec   = ds.data();
            d.m.fail = ds.data() + nf;
            radmc::Buffer<std::uint64_t, radmc::Space::Device> dv(vis.size());
            RADMC_CUDA_CHECK(
                cudaMemset(dv.data(), 0, vis.size() * sizeof(std::uint64_t)));
            if (photcount) d.last = dv.data(), d.visits = dv.data() + n;
            *nstop =
                radmc::run_photons<radmc::Cuda, radmc::PhotonRng>(radmc::Cuda{},
                    radmc::ThermalKernel{d},
                    nphot,
                    rng,
                    1 << 18,
                    256,
                    countwrite);
            radmc::deep_copy(e, de);
            radmc::deep_copy(spec, ds);
            radmc::deep_copy(vis, dv);
#endif
        } else
            *nstop =
                radmc::run_photons<radmc::Host, radmc::PhotonRng>(radmc::Host{},
                    radmc::ThermalKernel{t},
                    nphot,
                    rng,
                    4096,
                    64,
                    countwrite);
        if (spec.data()[nf])
            throw std::runtime_error("Too high temperature discovered, or a "
                                     "photon where Fortran stops (scattering "
                                     "species, direction or polarization)");
        for (std::size_t i = 0; i < n * ns; ++i) cumulener[i] += e.data()[i];
        for (std::size_t i = 0; i < nf; ++i) integerspec[i] += spec.data()[i];
        for (std::size_t c = 0; photcount && c < n; ++c)
            photcount[c] += double(vis.data()[n + c]);
        return 0;
    } catch (const std::exception &e) {
        std::snprintf(msg, len, "%s", e.what());
        return 1;
    }
}

namespace {

// What both image calls share: the formal solution and camera from the
// arguments, on the backend in use; run(exec, formal, camera, i0, warp)
// traces
template <class Run>
int render_image(const double *cam,
    const double              *zoom,
    int                        nfreq,
    const double              *freq,
    const double              *i0,
    const double              *kappa_a,
    const double              *kappa_s,
    const double              *scat,
    int                        nsrc,
    long long                 *stats,
    char                      *msg,
    int                        len,
    Run                        run) {
    try {
        radmc::Model &md   = radmc::model();
        const bool    dust = zoom[11] != 0; // else no dust is read
        const auto    none = radmc::CellView<double>{nullptr, 0};
        const auto    rho = dust ? md.field[RADMC_FIELD_RHO_DUST].host() : none;
        const std::size_t nf = nfreq, ns = rho.ncomp;
        radmc::Formal     f{
            md.grid,
            md.tree,
            md.has_tree,
            freq,
            rho,
            dust ? md.field[RADMC_FIELD_T_DUST].host() : none,
            {kappa_a, nf, ns},
            {kappa_s, nf, ns}
        };
        f.ns = int(zoom[15]), f.nfr = nf, f.scat_nc = std::size_t(zoom[16]);
        if (nsrc && dust)
            f.scatsrc = {scat, std::size_t(nsrc), f.scat_nc * f.ns};
        if ((f.aligned = zoom[17] != 0)) {
            f.amu   = md.table[RADMC_TABLE_CAM_ALIGN_MU].view();
            f.aorth = md.table[RADMC_TABLE_CAM_ALIGN_ORTH].view();
            f.apara = md.table[RADMC_TABLE_CAM_ALIGN_PARA].view();
            f.adir  = md.field[RADMC_FIELD_GRAINALIGN_DIR].host();
            f.aeff  = md.field[RADMC_FIELD_GRAINALIGN_EFF].host();
            for (int d = 0; d < 3; ++d)
                f.odir[d] = zoom[18 + d], f.osvec[d] = zoom[21 + d];
        }
        if ((f.second = zoom[24] != 0)) {
            f.interpol_jnu = zoom[25] != 0;
            for (int d = 0; d < 3; ++d) f.dim[d] = int(zoom[26 + d]);
            f.maxdphi = zoom[29];
            f.vsnu    = md.table[RADMC_TABLE_VERTEX_SNU].view();
            f.vanu    = md.table[RADMC_TABLE_VERTEX_ANU].view();
            if (md.has_tree)
                f.corners = md.itable[RADMC_ITABLE_CELL_CORNERS].view();
        }
        if (zoom[30] != 0) { // stars as spheres
            f.spheres    = md.spheres();
            f.incl_stars = int(zoom[31]);
            f.starlight  = md.table[RADMC_TABLE_CAM_STARLIGHT].view();
        }
        if (zoom[13] != 0) {
            f.csrc  = md.field[RADMC_FIELD_CELL_SRC].host();
            f.calp  = md.field[RADMC_FIELD_CELL_ALP].host();
            f.cinu0 = int(zoom[14]);
        }
        if ((f.ff = zoom[12] != 0)) {
            f.tgas = md.field[RADMC_FIELD_T_GAS].host();
            f.ne   = md.field[RADMC_FIELD_N_ELECTRON].host();
            f.ni   = md.field[RADMC_FIELD_N_ION].host();
        }
        int lflags[3] = {0, 0, 0}; // Formal::flags
        if ((f.lines = zoom[33] != 0)) {
            auto t  = [&](int id) { return md.table[id].view(); };
            auto it = [&](int id) { return md.itable[id].view(); };
            auto fl = [&](int id) { return md.field[id].host(); };
            f.ld = md.lines(), f.ltefly = zoom[34] != 0;
            f.nu0 = t(RADMC_TABLE_LINE_NU0), f.aud = t(RADMC_TABLE_LINE_AUD);
            f.umass     = t(RADMC_TABLE_LINE_UMASS);
            f.lleup     = t(RADMC_TABLE_LINE_LL_EUP);
            f.lledown   = t(RADMC_TABLE_LINE_LL_EDOWN);
            f.llgup     = t(RADMC_TABLE_LINE_LL_GUP);
            f.llgdown   = t(RADMC_TABLE_LINE_LL_GDOWN);
            f.active    = it(RADMC_ITABLE_LINE_ACTIVE);
            f.levelup   = it(RADMC_ITABLE_LINE_LEVELUP);
            f.leveldown = it(RADMC_ITABLE_LINE_LEVELDOWN);
            f.tgas      = fl(RADMC_FIELD_T_GAS);
            f.vel       = fl(RADMC_FIELD_GAS_VELOCITY);
            if (zoom[35] != 0) f.turb = fl(RADMC_FIELD_MICROTURB);
            if ((f.nsubmax = int(zoom[36])) > 0)
                f.levelpop = fl(RADMC_FIELD_LEVELPOP);
            if (zoom[37] != 0) f.ndens = fl(RADMC_FIELD_N_MOLEC);
            if (zoom[38] != 0) f.maser = fl(RADMC_FIELD_NLTE_MASER);
            if ((f.voigt = zoom[39] != 0))
                f.lorentz = fl(RADMC_FIELD_LORENTZ_DELTA);
            if ((f.devpop = zoom[40] != 0) &&
                !radmc_engine_has_userdef_levelpop())
                throw std::runtime_error(
                    "no device hook radmc_userdef_levelpop");
            if ((f.dopp = zoom[41] != 0)) {
                f.vline    = md.table[RADMC_TABLE_VERTEX_LINE].view();
                f.dopp_res = zoom[42], f.widthmargin = zoom[43];
                f.lorentz0 = zoom[44];
            }
            if (f.ld.nspec() > radmc::max_line_species)
                throw std::runtime_error("too many line species");
            f.flags = lflags;
        }
        if (md.grid.coord >= 100) f.faces = md.spher_faces();
        f.min_drr = zoom[5], f.max_dangle = zoom[6], f.min_dangle = zoom[7];
        f.cavity_relres = zoom[8], f.mode = int(zoom[9]);
        radmc::Camera c{
            {cam[0], cam[1], cam[2]},
            cam[3],
            cam[4],
            cam[5],
            cam[6],
            cam[7],
            cam[8],
            0
        };
        c.local = cam[10] != 0, c.proj = int(cam[14]);
        for (int d = 0; d < 3; ++d) c.obs[d] = cam[11 + d];
        c.zcs = cam[15], c.zsn = cam[16];
        c.shift = radmc::camera_shift(md.grid, c, cam[9]);
        // camera_compute_one_pixel's refinement around stars as spheres
        const radmc::PixelStars  pst{md.spheres(), zoom[32]};
        const radmc::PixelStars *ps =
            zoom[30] != 0 && zoom[31] == 1 ? &pst : nullptr;
        radmc::RectStats st;
        if (backend_in_use == RADMC_BACKEND_CUDA) {
#ifdef RADMC_CUDA
            // a thread per ray, or a warp per ray (each lane every 32nd
            // frequency) where that fills the GPU better: from 16
            // frequencies if the rays fit in its resident threads, else
            // from 128 (measured, RTX 5070 Ti)
            int dev, sms, tpsm;
            RADMC_CUDA_CHECK(cudaGetDevice(&dev));
            RADMC_CUDA_CHECK(cudaDeviceGetAttribute(&sms,
                cudaDevAttrMultiProcessorCount,
                dev));
            RADMC_CUDA_CHECK(cudaDeviceGetAttribute(&tpsm,
                cudaDevAttrMaxThreadsPerMultiProcessor,
                dev));
            DeviceCopies                             dc;
            radmc::Buffer<int, radmc::Space::Device> dfl(3);
            RADMC_CUDA_CHECK(cudaMemset(dfl.data(), 0, 3 * sizeof(int)));
            radmc::Formal d = on_device(f, md, dc, nf);
            if (f.lines) d.flags = dfl.data();
            st = run(radmc::Cuda{},
                d,
                c,
                dc.copy(i0, nf * f.ns),
                radmc::WarpRule{std::size_t(sms) * tpsm, 16, 128},
                ps);
            RADMC_CUDA_CHECK(cudaMemcpy(lflags,
                dfl.data(),
                3 * sizeof(int),
                cudaMemcpyDeviceToHost));
#endif
        } else st = run(radmc::Host{}, f, c, i0, radmc::WarpRule{}, ps);
        stats[0] = st.npixtot, stats[1] = st.npixfine, stats[2] = st.nstuck;
        stats[3] = st.warn, stats[4] = st.tauwarn, stats[5] = st.nbadtau;
        stats[6] = lflags[0], stats[7] = lflags[1] + 2 * lflags[2];
        return 0;
    } catch (const std::exception &e) {
        std::snprintf(msg, len, "%s", e.what());
        return 1;
    }
}

} // namespace

extern "C" int radmc_engine_render_rect(const double *cam,
    const int                                        *pix,
    const double                                     *zoom,
    int                                               nfreq,
    int                                               inu0,
    int                                               inu1,
    const double                                     *freq,
    const double                                     *i0,
    const double                                     *kappa_a,
    const double                                     *kappa_s,
    const double                                     *scat,
    int                                               nsrc,
    double                                           *image,
    long long                                        *stats,
    char                                             *msg,
    int                                               len) {
    const radmc::RectImage
        im{pix[0], pix[1], zoom[0], zoom[1], zoom[2], zoom[3], pix[2], zoom[4]};
    return render_image(cam,
        zoom,
        nfreq,
        freq,
        i0,
        kappa_a,
        kappa_s,
        scat,
        nsrc,
        stats,
        msg,
        len,
        [&](auto                     e,
            const radmc::Formal     &f,
            const radmc::Camera     &c,
            const double            *in,
            radmc::WarpRule          w,
            const radmc::PixelStars *ps) {
            return radmc::render_rect(e,
                f,
                c,
                im,
                nfreq,
                inu0,
                inu1,
                in,
                image,
                w,
                ps);
        });
}

extern "C" int radmc_engine_render_tausurf(const double *cam,
    const int                                           *pix,
    const double                                        *zoom,
    int                                                  nfreq,
    int                                                  inu0,
    int                                                  inu1,
    const double                                        *freq,
    const double                                        *i0,
    const double                                        *kappa_a,
    const double                                        *kappa_s,
    const double                                        *scat,
    int                                                  nsrc,
    double                                              *image,
    double                                              *xyz,
    long long                                           *stats,
    char                                                *msg,
    int                                                  len) {
    const radmc::RectImage
        im{pix[0], pix[1], zoom[0], zoom[1], zoom[2], zoom[3], 0, zoom[4]};
    return render_image(cam,
        zoom,
        nfreq,
        freq,
        i0,
        kappa_a,
        kappa_s,
        scat,
        nsrc,
        stats,
        msg,
        len,
        [&](auto                 e,
            const radmc::Formal &f,
            const radmc::Camera &c,
            const double        *in,
            radmc::WarpRule      w,
            const radmc::PixelStars *) { // no stars refinement
            return radmc::render_tausurf(e,
                f,
                c,
                im,
                zoom[10],
                nfreq,
                inu0,
                inu1,
                in,
                image,
                xyz,
                w);
        });
}

extern "C" int radmc_engine_render_points(const double *cam,
    int                                                 n,
    const double                                       *pxy,
    const double                                       *zoom,
    int                                                 nfreq,
    int                                                 inu0,
    int                                                 inu1,
    const double                                       *freq,
    const double                                       *i0,
    const double                                       *kappa_a,
    const double                                       *kappa_s,
    const double                                       *scat,
    int                                                 nsrc,
    double                                             *image,
    long long                                          *stats,
    char                                               *msg,
    int                                                 len) {
    return render_image(cam,
        zoom,
        nfreq,
        freq,
        i0,
        kappa_a,
        kappa_s,
        scat,
        nsrc,
        stats,
        msg,
        len,
        [&](auto                 e,
            const radmc::Formal &f,
            const radmc::Camera &c,
            const double        *in,
            radmc::WarpRule      w,
            const radmc::PixelStars *) { // no stars refinement
            radmc::Buffer<radmc::SubPixel> h(n);
            for (int p = 0; p < n; ++p)
                h.data()[p] = {pxy[2 * p], pxy[2 * p + 1], 0, 0};
            return radmc::render_points(e,
                f,
                c,
                std::move(h),
                0,
                0,
                nfreq,
                inu0,
                inu1,
                in,
                image,
                w);
        });
}

// The model's non-LTE data (ip, dp: radmc_engine_nlte_levelpop's)
radmc::NlteData
nlte_data(const radmc::Model &md, const int *ip, const double *dp) {
    auto t  = [&](int id) { return md.table[id].view(); };
    auto it = [&](int id) { return md.itable[id].view(); };
    auto fl = [&](int id) {
        return md.field[id].version() ? md.field[id].host()
                                      : radmc::CellView<double>{};
    };
    radmc::NlteData f;
    f.ld  = md.lines();
    f.nu0 = t(RADMC_TABLE_LINE_NU0), f.aud = t(RADMC_TABLE_LINE_AUD);
    f.umass     = t(RADMC_TABLE_LINE_UMASS);
    f.ctemp     = t(RADMC_TABLE_LINE_COLL_TEMP),
    f.crate     = t(RADMC_TABLE_LINE_COLL_RATE);
    f.levelup   = it(RADMC_ITABLE_LINE_LEVELUP),
    f.leveldown = it(RADMC_ITABLE_LINE_LEVELDOWN);
    f.coll = it(RADMC_ITABLE_LINE_COLL), f.cup = it(RADMC_ITABLE_LINE_COLL_UP);
    f.cdown = it(RADMC_ITABLE_LINE_COLL_DOWN);
    f.tgas = fl(RADMC_FIELD_T_GAS), f.ndens = fl(RADMC_FIELD_N_MOLEC);
    f.partner = fl(RADMC_FIELD_COLLPARTNER),
    f.vel     = fl(RADMC_FIELD_GAS_VELOCITY);
    f.turb    = fl(RADMC_FIELD_MICROTURB),
    f.lscale  = fl(RADMC_FIELD_ESCPROB_LENGTH);
    f.grid = md.grid, f.tree = md.tree, f.has_tree = md.has_tree;
    f.mode = ip[0], f.maxiter = ip[1];
    for (int d = 0; d < 3; ++d) f.dims[d] = ip[2 + d];
    f.nlevmax = ip[5], f.nlinmax = ip[6], f.npartmax = ip[7],
    f.ntransmax = ip[8];
    f.nsubmax = ip[9], f.full = ip[10] != 0;
    f.convcrit = dp[0], f.speed = dp[1], f.tbg = dp[2];
    return f;
}

extern "C" int radmc_engine_nlte_levelpop(const int *ip,
    const double                                    *dp,
    double                                          *pop,
    int                                             *flags,
    double                                          *stats,
    int                                             *ilevmax,
    char                                            *msg,
    int                                              len) {
    try {
        auto             &md = radmc::model();
        radmc::NlteData   f  = nlte_data(md, ip, dp);
        const std::size_t n  = md.field[RADMC_FIELD_T_GAS].ncells();
        const int         ns = f.ld.nspec();
        if (!n || !ns || !f.ndens.data || !f.partner.data ||
            (f.mode == 3 && !f.vel.data))
            throw std::runtime_error("non-LTE data or fields not exported");
        const std::size_t nd = f.ndouble(), ni = f.nint();
        const std::size_t per = nd * sizeof(double) + ni * sizeof(int);
        std::vector<int>  it(n), so(n), il(n * ns);
        if (backend_in_use == RADMC_BACKEND_CUDA) {
#ifdef RADMC_CUDA
            const std::size_t np = std::size_t(f.nsubmax) * ns * n;
            DeviceCopies      dc;
            for (auto *v : {&f.ld.energy,
                     &f.ld.gdeg,
                     &f.nu0,
                     &f.aud,
                     &f.umass,
                     &f.ctemp,
                     &f.crate})
                dc.copy(*v);
            for (auto *v : {&f.ld.species,
                     &f.ld.levsub,
                     &f.levelup,
                     &f.leveldown,
                     &f.coll,
                     &f.cup,
                     &f.cdown})
                dc.copy(*v);
            on_device(f.grid, f.tree, f.has_tree, md, dc);
            auto dv = [&](int id) {
                return md.field[id].version() ? md.field[id].device()
                                              : radmc::CellView<double>{};
            };
            f.tgas = dv(RADMC_FIELD_T_GAS), f.ndens = dv(RADMC_FIELD_N_MOLEC);
            f.partner = dv(RADMC_FIELD_COLLPARTNER),
            f.vel     = dv(RADMC_FIELD_GAS_VELOCITY);
            f.turb    = dv(RADMC_FIELD_MICROTURB),
            f.lscale  = dv(RADMC_FIELD_ESCPROB_LENGTH);
            radmc::Buffer<double, radmc::Space::Device> dpop(np);
            radmc::Buffer<int, radmc::Space::Device>    dfl(n), dit(n), dso(n),
                dil(n * ns);
            RADMC_CUDA_CHECK(cudaMemcpy(dpop.data(),
                pop,
                np * sizeof(double),
                cudaMemcpyHostToDevice));
            std::size_t fr = 0, tot = 0;
            RADMC_CUDA_CHECK(cudaMemGetInfo(&fr, &tot));
            const std::size_t nb =
                std::max<std::size_t>(1, std::min(n, fr / 2 / per));
            radmc::Buffer<double, radmc::Space::Device> w(nb * nd);
            radmc::Buffer<int, radmc::Space::Device>    wi(nb * ni);
            for (std::size_t c0 = 0; c0 < n; c0 += nb)
                radmc::nlte_batch(radmc::Cuda{},
                    f,
                    dpop.data(),
                    c0,
                    std::min(nb, n - c0),
                    w.data(),
                    wi.data(),
                    true,
                    dfl.data(),
                    dit.data(),
                    dso.data(),
                    dil.data());
            RADMC_CUDA_CHECK(cudaDeviceSynchronize());
            RADMC_CUDA_CHECK(cudaMemcpy(pop,
                dpop.data(),
                np * sizeof(double),
                cudaMemcpyDeviceToHost));
            RADMC_CUDA_CHECK(cudaMemcpy(flags,
                dfl.data(),
                n * sizeof(int),
                cudaMemcpyDeviceToHost));
            RADMC_CUDA_CHECK(cudaMemcpy(it.data(),
                dit.data(),
                n * sizeof(int),
                cudaMemcpyDeviceToHost));
            RADMC_CUDA_CHECK(cudaMemcpy(so.data(),
                dso.data(),
                n * sizeof(int),
                cudaMemcpyDeviceToHost));
            RADMC_CUDA_CHECK(cudaMemcpy(il.data(),
                dil.data(),
                n * ns * sizeof(int),
                cudaMemcpyDeviceToHost));
#endif
        } else {
            // a batch's scratch within 256 MiB
            const std::size_t   nb = std::max<std::size_t>(1,
                std::min(n, (std::size_t(256) << 20) / per));
            std::vector<double> w(nb * nd);
            std::vector<int>    wi(nb * ni);
            for (std::size_t c0 = 0; c0 < n; c0 += nb)
                radmc::nlte_batch(radmc::Host{},
                    f,
                    pop,
                    c0,
                    std::min(nb, n - c0),
                    w.data(),
                    wi.data(),
                    false,
                    flags,
                    it.data(),
                    so.data(),
                    il.data());
        }
        // the cells Fortran need not redo: their iterations, solves, levels
        stats[0] = stats[1] = 0;
        for (std::size_t c = 0; c < n; ++c) {
            if (flags[c] & (radmc::NLTE_REDO | radmc::NLTE_STOP)) continue;
            stats[0] += it[c], stats[1] += so[c];
            for (int s = 0; s < ns; ++s)
                ilevmax[s] = std::max(ilevmax[s], il[ns * c + s]);
        }
        return 0;
    } catch (const std::exception &e) {
        std::snprintf(msg, len, "%s", e.what());
        return 1;
    }
}

extern "C" int radmc_engine_lte_levelpop(double *pop,
    int                                          nsubmax,
    int                                         *below,
    int                                         *above,
    char                                        *msg,
    int                                          len) {
    try {
        auto             &md = radmc::model();
        radmc::LineData   L  = md.lines();
        auto             &ft = md.field[RADMC_FIELD_T_GAS];
        auto             &fn = md.field[RADMC_FIELD_N_MOLEC];
        const std::size_t n  = ft.ncells();
        if (!ft.version() || !fn.version() || fn.ncells() != n || !L.nspec())
            throw std::runtime_error("line data or fields not exported");
        double s = 0;
        if (backend_in_use == RADMC_BACKEND_CUDA) {
#ifdef RADMC_CUDA
            const std::size_t np = std::size_t(nsubmax) * L.nspec() * n;
            DeviceCopies      dc;
            for (auto *v : {&L.energy, &L.gdeg, &L.ptemp, &L.pfunc})
                dc.copy(*v);
            for (auto *v : {&L.species, &L.levsub}) dc.copy(*v);
            radmc::Buffer<double, radmc::Space::Device> d(np);
            RADMC_CUDA_CHECK(cudaMemcpy(d.data(),
                pop,
                np * sizeof(double),
                cudaMemcpyHostToDevice));
            s = radmc::lte_all(radmc::Cuda{},
                L,
                ft.device(),
                fn.device(),
                d.data(),
                nsubmax,
                n);
            RADMC_CUDA_CHECK(cudaMemcpy(pop,
                d.data(),
                np * sizeof(double),
                cudaMemcpyDeviceToHost));
#endif
        } else
            s = radmc::lte_all(radmc::Host{},
                L,
                ft.host(),
                fn.host(),
                pop,
                nsubmax,
                n);
        *above = s > double(n);
        *below = s > 0 && !*above;
        return 0;
    } catch (const std::exception &e) {
        std::snprintf(msg, len, "%s", e.what());
        return 1;
    }
}
