// Non-LTE level populations per cell (lines_mode 3: LVG, with escape
// probability if a length scale is given; 4: optically thin), as
// lines_compute_and_store_local_populations does them: the velocity
// gradient (lines_compute_velgradient), the collision rates
// (lines_compute_collrates), the statistical equilibrium
// (lines_solve_statequil: Numerical Recipes' ludcmp and lubksb), the LVG
// iteration (lines_compute_lvgpop). Every operation is in Fortran's order.
// A cell where Fortran would print (a singular matrix, no convergence,
// negative or badly normalized populations, no neighbours) is flagged for
// Fortran to recompute; one where it stops (beyond a collision table) too.
#pragma once

#include <cmath>
#include <radmc/lines.hpp>
#include <radmc/octree.hpp>

namespace radmc {

// What a cell's populations need beyond LineData
struct NlteData {
    LineData          ld;
    TableView<double> nu0, aud, umass;    // (iline | -, ispec)
    TableView<double> ctemp, crate;       // RADMC_TABLE_LINE_COLL_*
    TableView<int>    levelup, leveldown; // (iline, ispec)
    TableView<int>    coll, cup, cdown;   // RADMC_ITABLE_LINE_COLL*
    CellView<double>  tgas, ndens, partner, vel, turb, lscale;
    RegularGrid       grid;
    Octree            tree;
    bool              has_tree = false;
    int               dims[3]  = {0, 0, 0}; // amr_xdim, amr_ydim, amr_zdim
    int               mode     = 3;         // lines_mode 3 or 4
    int               maxiter  = 100;       // lines_nonlte_maxiter
    double            convcrit = 1e-2, speed = 0.5, tbg = 2.73;
    int               npartmax = 0, ntransmax = 0;
    bool              full    = false; // levelpop: all levels, not the subset
    int               nlevmax = 0, nlinmax = 0, nsubmax = 0;

    RADMC_HD int      nlev(int s) const { return ld.species(1, s); }
    RADMC_HD int      nlin(int s) const { return ld.species(2, s); }
    RADMC_HD int      npart(int s) const { return coll(2, npartmax * s); }
    RADMC_HD int ntemp(int p, int s) const { return coll(0, p + npartmax * s); }
    RADMC_HD int ntrans(int p, int s) const {
        return coll(1, p + npartmax * s);
    }
    // doubles and ints of one cell's scratch
    RADMC_HD std::size_t ndouble() const {
        return std::size_t(nlevmax) * (nlevmax + 4) + 2 * nlinmax +
               2 * std::size_t(ntransmax) * npartmax;
    }
    RADMC_HD std::size_t nint() const { return std::size_t(nlevmax); }
};

// A cell's scratch: element k at p[k * stride] (host: one cell after the
// other, stride 1; device: the cells of a batch interleaved)
template <class T> struct Strided {
    T               *p;
    std::size_t      stride;
    RADMC_HD T      &operator[](std::size_t k) const { return p[k * stride]; }
    RADMC_HD Strided at(std::size_t k) const {
        return {p + k * stride, stride};
    }
};

enum : int { NLTE_REDO = 1, NLTE_MASER = 2, NLTE_STOP = 4 };

// gasvelocity(d) of node k, averaged over its children as
// lines_amr_recursive_velo does (depth first, in their order)
RADMC_HD double tree_velocity(const NlteData &f, int k, int d) {
    struct Frame {
        int    k, c;
        double sum;
    } st[64];
    int       top = 0;
    const int nch =
        1 << (int(f.tree.active[0]) + f.tree.active[1] + f.tree.active[2]);
    st[0] = {k, 0, 0.0};
    for (;;) {
        Frame &fr = st[top];
        if (fr.c == nch) {
            const double v = fr.sum / nch;
            if (top == 0) return v;
            --top;
            st[top].sum = st[top].sum + v;
            ++st[top].c;
            continue;
        }
        const int ch = f.tree.child0[fr.k] + fr.c;
        if (f.tree.child0[ch] < 0) {
            fr.sum = fr.sum + f.vel(f.tree.cell[ch], d);
            ++fr.c;
        } else st[++top] = {ch, 0, 0.0};
    }
}

// lines_compute_velgradient (average): false if the cell has no neighbour
// (Fortran warns and takes 0)
RADMC_HD bool velgradient(const NlteData &f, int c, double &vg) {
    double pos0[3], fac[3] = {1, 1, 1}, lo[3], hi[3];
    int    node = -1, ix[3] = {0, 0, 0};
    if (f.has_tree) {
        node = f.tree.node[c];
        f.tree.bounds(node, lo, hi);
        for (int d = 0; d < 3; ++d) pos0[d] = 0.5 * (lo[d] + hi[d]);
    } else {
        ix[0] = c % f.grid.n[0];
        ix[1] = c / f.grid.n[0] % f.grid.n[1];
        ix[2] = c / (f.grid.n[0] * f.grid.n[1]);
        for (int d = 0; d < 3; ++d)
            pos0[d] = 0.5 * (f.grid.xi[d][ix[d]] + f.grid.xi[d][ix[d] + 1]);
    }
    if (f.grid.coord >= 100)
        fac[1] = pos0[0], fac[2] = pos0[0] * std::sin(pos0[1]);
    const double *v0        = &f.vel(c, 0);
    double        sum       = 0;
    int           num       = 0;
    const int     stride[3] = {1, f.grid.n[0], f.grid.n[0] * f.grid.n[1]};
    for (int d = 0; d < 3; ++d) {
        if (!f.dims[d]) continue;
        for (int up = 0; up < 2; ++up) {
            double pos1, v1;
            if (f.has_tree) {
                const int nb = f.tree.nbr[6 * node + 2 * d + up];
                if (nb < 0) continue;
                f.tree.bounds(nb, lo, hi);
                pos1 = 0.5 * (lo[d] + hi[d]);
                v1   = f.tree.child0[nb] < 0 ? f.vel(f.tree.cell[nb], d)
                                             : tree_velocity(f, nb, d);
            } else { // a cyclic neighbour is never used (Fortran's branch)
                const int i = ix[d] + (up ? 1 : -1);
                if (i < 0 || i >= f.grid.n[d]) continue;
                pos1 = 0.5 * (f.grid.xi[d][i] + f.grid.xi[d][i + 1]);
                v1   = f.vel(c + (up ? stride[d] : -stride[d]), d);
            }
            const double ds =
                up ? (pos1 - pos0[d]) * fac[d] : (pos0[d] - pos1) * fac[d];
            sum = sum + std::fabs(up ? (v1 - v0[d]) / ds : (v0[d] - v1) / ds);
            ++num;
        }
    }
    vg = num ? sum / num : 0.0;
    return num > 0;
}

// lines_compute_collrates of species s at temperature t in cell c, its
// partners' densities by their names (lines_partner_numberdens): rud, rdu
// (itrans + ntransmax * ipartner); false beyond a table (Fortran stops)
RADMC_HD bool collrates(const NlteData &f,
    int                                 s,
    int                                 c,
    double                              t,
    Strided<double>                     rud,
    Strided<double>                     rdu) {
    for (int p = 0; p < f.npart(s); ++p) {
        const int     j = p + f.npartmax * s, n = f.ntemp(p, s);
        const double  pd = f.partner(c, f.coll(3, j) - 1);
        const double *tt = &f.ctemp(0, j);
        int           it = hunt(tt, n, t);
        double        eps;
        if (it >= n) return false;
        if (it >= 1) eps = (t - tt[it - 1]) / (tt[it] - tt[it - 1]);
        else it = 1, eps = 0;
        if (eps < 0 || eps > 1) return false; // stop 7729
        for (int k = 0; k < f.ntrans(p, s); ++k) {
            const int         u = f.cup(k, j) - 1, w = f.cdown(k, j) - 1;
            const double     *r = &f.crate(0, k + std::size_t(f.ntransmax) * j);
            const std::size_t o = k + std::size_t(f.ntransmax) * p;
            rud[o]              = pd * ((1.0 - eps) * r[it - 1] + eps * r[it]);
            const double gratio = f.ld.gdeg(u, s) / f.ld.gdeg(w, s);
            const double dendivk =
                double(1.4387519f) * (f.ld.energy(u, s) - f.ld.energy(w, s));
            rdu[o] = gratio * rud[o] * std::exp(-dendivk / t);
        }
    }
    return true;
}

// Numerical Recipes' ludcmp (mathroutines_module) on a(i + n j): false if
// singular
RADMC_HD bool
ludcmp(Strided<double> a, int n, Strided<int> indx, Strided<double> vv) {
    constexpr double tiny = double(1.0e-20f);
    auto             A    = [&](int i, int j) -> double                &{
        return a[i + std::size_t(n) * j];
    };
    for (int i = 0; i < n; ++i) {
        double aamax = 0;
        for (int j = 0; j < n; ++j)
            if (std::fabs(A(i, j)) > aamax) aamax = std::fabs(A(i, j));
        if (aamax == 0) return false;
        vv[i] = 1.0 / aamax;
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < j; ++i) {
            double sum = A(i, j);
            for (int k = 0; k < i; ++k) sum = sum - A(i, k) * A(k, j);
            A(i, j) = sum;
        }
        double aamax = 0;
        int    imax  = j;
        for (int i = j; i < n; ++i) {
            double sum = A(i, j);
            for (int k = 0; k < j; ++k) sum = sum - A(i, k) * A(k, j);
            A(i, j)          = sum;
            const double dum = vv[i] * std::fabs(sum);
            if (dum >= aamax) imax = i, aamax = dum;
        }
        if (j != imax) {
            for (int k = 0; k < n; ++k) {
                const double dum = A(imax, k);
                A(imax, k)       = A(j, k);
                A(j, k)          = dum;
            }
            vv[imax] = vv[j];
        }
        indx[j] = imax;
        if (A(j, j) == 0) A(j, j) = tiny;
        if (j != n - 1) {
            const double dum = 1.0 / A(j, j);
            for (int i = j + 1; i < n; ++i) A(i, j) = A(i, j) * dum;
        }
    }
    return true;
}

// lubksb (mathroutines_module)
RADMC_HD void
lubksb(Strided<double> a, int n, Strided<int> indx, Strided<double> b) {
    auto A  = [&](int i, int j) { return a[i + std::size_t(n) * j]; };
    int  ii = -1;
    for (int i = 0; i < n; ++i) {
        const int ll  = indx[i];
        double    sum = b[ll];
        b[ll]         = b[i];
        if (ii >= 0)
            for (int j = ii; j < i; ++j) sum = sum - A(i, j) * b[j];
        else if (sum != 0) ii = i;
        b[i] = sum;
    }
    for (int i = n - 1; i >= 0; --i) {
        double sum = b[i];
        for (int j = i + 1; j < n; ++j) sum = sum - A(i, j) * b[j];
        b[i] = sum / A(i, i);
    }
}

// lines_solve_statequil: the normalized populations pop; 0, or Fortran's
// error (1 negative, 2 singular, 3 normalization: it prints for each)
RADMC_HD int statequil(const NlteData &f,
    int                                s,
    Strided<double>                    jbar,
    Strided<double>                    beta,
    Strided<double>                    rud,
    Strided<double>                    rdu,
    Strided<double>                    m,
    Strided<double>                    vv,
    Strided<int>                       indx,
    Strided<double>                    pop) {
    constexpr double hh = 6.6262000e-27, cc = 2.9979245800000e10;
    constexpr double const2 = cc * cc / (2 * hh);
    const int        n      = f.nlev(s);
    auto             M      = [&](int k, int i) -> double                  &{
        return m[k + std::size_t(n) * i];
    };
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k) M(k, i) = 0;
    for (int l = 0; l < f.nlin(s); ++l) {
        const int    u = f.levelup(l, s) - 1, w = f.leveldown(l, s) - 1;
        const double n0     = f.nu0(l, s);
        const double gratio = f.ld.gdeg(u, s) / f.ld.gdeg(w, s);
        const double bud    = f.aud(l, s) * const2 / (n0 * n0 * n0);
        const double bdu    = bud * gratio;
        M(u, w)             = M(u, w) + bdu * jbar[l];
        M(u, u)             = M(u, u) - bud * jbar[l] - f.aud(l, s) * beta[l];
        M(w, u)             = M(w, u) + bud * jbar[l] + f.aud(l, s) * beta[l];
        M(w, w)             = M(w, w) - bdu * jbar[l];
    }
    for (int p = 0; p < f.npart(s); ++p) {
        const int j = p + f.npartmax * s;
        for (int k = 0; k < f.ntrans(p, s); ++k) {
            const int         u = f.cup(k, j) - 1, w = f.cdown(k, j) - 1;
            const std::size_t o = k + std::size_t(f.ntransmax) * p;
            M(u, w)             = M(u, w) + rdu[o];
            M(u, u)             = M(u, u) - rud[o];
            M(w, u)             = M(w, u) + rud[o];
            M(w, w)             = M(w, w) - rdu[o];
        }
    }
    for (int i = 0; i < n; ++i) M(0, i) = 1;
    for (int i = 0; i < n; ++i) pop[i] = 0;
    pop[0] = 1;
    if (!ludcmp(m, n, indx, vv)) return 2;
    lubksb(m, n, indx, pop);
    double sum = 0;
    int    err = 0;
    for (int i = 0; i < n; ++i) {
        sum = sum + pop[i];
        if (pop[i] < 0) pop[i] = 0, err = 1;
    }
    if (std::fabs(1.0 - sum) > 1e-2) err = 3;
    return err;
}

// The populations of species s in cell c (pop, normalized to the number
// density), lines_compute_lvgpop or _optthinpop; flags NLTE_*; iter: the
// LVG iterations
RADMC_HD int nlte_species(const NlteData &f,
    int                                   s,
    int                                   c,
    double                                vg,
    Strided<double>                       w,
    Strided<int>                          wi,
    int                                  &iter) {
    constexpr double  hh = 6.6262000e-27, cc = 2.9979245800000e10;
    constexpr double  kk = 1.3807e-16, pi = 3.14159265358979323846264338328;
    constexpr double  sqrtpi = 1.772453850905515881919;
    constexpr double  const2 = cc * cc / (2 * hh);
    constexpr double  fgaus  = cc * cc * cc / (8.0 * pi * double(1.0645f));
    constexpr double  floor  = double(1.0e-30f);
    const int         n = f.nlev(s), nl = f.nlin(s);
    const std::size_t nm = std::size_t(f.nlevmax) * f.nlevmax,
                      nt = std::size_t(f.ntransmax) * f.npartmax;
    Strided<double>   m = w, vv = w.at(nm), pop = w.at(nm + f.nlevmax);
    Strided<double>   old  = w.at(nm + 2 * f.nlevmax),
                      old2 = w.at(nm + 3 * f.nlevmax);
    Strided<double>   jbar = w.at(nm + 4 * f.nlevmax),
                      beta = w.at(nm + 4 * f.nlevmax + f.nlinmax);
    Strided<double>   rud  = w.at(nm + 4 * f.nlevmax + 2 * f.nlinmax),
                      rdu  = rud.at(nt);
    const double      t = f.tgas(c), nrdens = f.ndens(c, s);
    if (!collrates(f, s, c, t, rud, rdu)) return NLTE_STOP;
    if (f.mode == 4) {
        for (int l = 0; l < nl; ++l) jbar[l] = 0, beta[l] = 1;
        if (statequil(f, s, jbar, beta, rud, rdu, m, vv, wi, pop))
            return NLTE_REDO;
        for (int i = 0; i < n; ++i) pop[i] = nrdens * pop[i];
        return 0;
    }
    for (int i = 0; i < n; ++i) pop[i] = 0, old[i] = 0;
    const bool esc = f.lscale.data != nullptr;
    for (int it = 1; it <= f.maxiter; ++it) {
        ++iter;
        bool maser = false;
        for (int i = 0; i < n; ++i) old2[i] = old[i], old[i] = pop[i];
        for (int l = 0; l < nl; ++l) {
            const int    w0 = f.leveldown(l, s) - 1, u = f.levelup(l, s) - 1;
            const double n0 = f.nu0(l, s);
            if (it == 1) beta[l] = 0;
            else {
                double tau = 1e90;
                if (vg > 0)
                    tau =
                        fgaus / (n0 * n0 * n0) * f.aud(l, s) * nrdens /
                        (vg + 1e-90) *
                        (pop[w0] * f.ld.gdeg(u, s) / f.ld.gdeg(w0, s) - pop[u]);
                if (esc) {
                    const double tb = f.turb.data ? f.turb(c) : 0.0;
                    const double a =
                        std::sqrt(tb * tb + 2 * kk * t / f.umass(s));
                    const double phi0   = cc / (a * n0 * sqrtpi);
                    const double gratio = f.ld.gdeg(u, s) / f.ld.gdeg(w0, s);
                    const double bud    = f.aud(l, s) * const2 / (n0 * n0 * n0);
                    const double bdu    = bud * gratio;
                    const double tau0   = (hh * n0 / (4 * pi)) * phi0 *
                                          (pop[w0] * bdu - pop[u] * bud) *
                                          nrdens * f.lscale(c);
                    if (tau > tau0) tau = tau0;
                }
                if (tau < 0) tau = 0, maser = true;
                if (tau > 1.0e-5) {
                    beta[l] = (1.0 - std::exp(-tau)) / tau;
                    if (beta[l] > 1) beta[l] = 1;
                } else beta[l] = 1.0 - 0.5 * tau + tau * tau / 6.0;
            }
            jbar[l] = beta[l] * bplanck(f.tbg, n0);
        }
        if (statequil(f, s, jbar, beta, rud, rdu, m, vv, wi, pop))
            return NLTE_REDO;
        for (int l = 0; l < nl; ++l) {
            const int u = f.levelup(l, s) - 1, w0 = f.leveldown(l, s) - 1;
            if (pop[u] < floor) pop[u] = floor;
            if (pop[w0] < floor) pop[w0] = floor;
        }
        bool slow = false;
        for (int i = 0; i < n; ++i)
            if ((pop[i] - old[i]) * (old[i] - old2[i]) < 0) slow = true;
        if (slow)
            for (int i = 0; i < n; ++i)
                pop[i] = f.speed * pop[i] + (1.0 - f.speed) * old[i];
        int conv = 0;
        if (it > 1)
            for (int i = 0; i < n; ++i) {
                const double cf = (pop[i] - old[i]) / (old[i] + 1e-90);
                if (std::fabs(cf) > f.convcrit) break;
                ++conv;
            }
        if (conv >= n) {
            for (int i = 0; i < n; ++i) pop[i] = nrdens * pop[i];
            return maser ? NLTE_MASER : 0;
        }
    }
    return NLTE_REDO; // no convergence: Fortran's slow solver or its stop
}

// One cell: its stored populations levelpop(ilevsub, ispec), the flags,
// the LVG iterations and solves, and per species the highest level with a
// population above 1e-15 of the number density (ilev, 0 if none)
RADMC_HD int nlte_cell(const NlteData &f,
    int                                c,
    double                            *levelpop,
    Strided<double>                    w,
    Strided<int>                       wi,
    int                               &iter,
    int                               &solves,
    int                               *ilev) {
    double vg = 0;
    if (f.mode == 3 && !velgradient(f, c, vg)) return NLTE_REDO;
    const std::size_t nm    = std::size_t(f.nlevmax) * f.nlevmax;
    Strided<double>   pop   = w.at(nm + f.nlevmax);
    int               flags = 0;
    for (int s = 0; s < f.ld.nspec(); ++s) {
        ilev[s] = 0;
        if (!f.ld.fullmolec(s)) continue;
        if (f.mode == 3) ++solves;
        flags |= nlte_species(f, s, c, vg, w, wi, iter);
        if (flags & (NLTE_REDO | NLTE_STOP)) return flags;
        double *lp = levelpop + std::size_t(f.nsubmax) * s;
        if (f.full)
            for (int k = 0; k < f.nlev(s); ++k) lp[k] = pop[k];
        else
            for (int k = 0; k < f.ld.nsub(s); ++k)
                lp[k] = pop[f.ld.levsub(k, s) - 1];
        int l = f.nlev(s);
        for (; l >= 1; --l)
            if (pop[l - 1] > 1e-15 * f.ndens(c, s)) break;
        ilev[s] = l;
    }
    return flags;
}

// nlte_cell for cells c0 .. c0 + nb - 1, with scratch w (nb ndouble()) and
// wi (nb nint()): interleaved (cell fastest) if inter, else cell by cell.
// Per cell: flags, iter, solves, ilev (nspec).
template <class Exec>
void nlte_batch(Exec exec,
    const NlteData   f,
    double          *levelpop,
    std::size_t      c0,
    std::size_t      nb,
    double          *w,
    int             *wi,
    bool             inter,
    int             *flags,
    int             *iter,
    int             *solves,
    int             *ilev) {
    const std::size_t nd = f.ndouble(), ni = f.nint();
    const std::size_t ld = std::size_t(f.nsubmax) * f.ld.nspec();
    const int         ns = f.ld.nspec();
    launch(
        exec,
        nb,
        RADMC_LAMBDA(std::size_t i) {
            const std::size_t c = c0 + i;
            Strided<double>   wd{inter ? w + i : w + i * nd, inter ? nb : 1};
            Strided<int>      wn{inter ? wi + i : wi + i * ni, inter ? nb : 1};
            int               it = 0, so = 0;
            flags[c]  = nlte_cell(f,
                int(c),
                levelpop + ld * c,
                wd,
                wn,
                it,
                so,
                ilev + ns * c);
            iter[c]   = it;
            solves[c] = so;
        });
}

} // namespace radmc
