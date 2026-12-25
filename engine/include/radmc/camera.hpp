// The camera: camera_set_ray (camera module), with the same arithmetic,
// for an observer at infinity or a local one, and the pixel loop of
// camera_make_rect_image with camera_compute_one_pixel's sub-pixeling, and
// its tau surface; stars as spheres (camera_set_ray_stars_pntsrc,
// camera_check_starsphere_in_pixel).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstring>
#include <radmc/formal.hpp>
#include <radmc/launch.hpp>
#include <vector>

namespace radmc {

struct Camera {
    double pointing[3];      // camera_pointing_position
    double cpa, spa, ct, st; // cos and sin of posang and theta
    double cph, sph;         // and of phi
    double shift;            // how far back rays start: camera_shift
    // a local observer (camera_localobserver) at obs: projection
    // camera_localobs_projection, cos and sin of camera_localobs_zenith
    bool   local = false;
    double obs[3]{};
    int    proj = 1;
    double zcs = 1, zsn = 0;
};

// camera_set_ray's distance from the pointing position at which rays start
inline double
camera_shift(const RegularGrid &g, const Camera &c, double maxexterndist) {
    const double *o     = c.local ? c.obs : c.pointing;
    double        shift = std::sqrt(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]);
    if (maxexterndist > 0) shift = shift + 2 * maxexterndist;
    auto ext = [&](int d) {
        return std::fmax(std::fabs(g.xi[d][0]), std::fabs(g.xi[d][g.n[d]]));
    };
    if (g.coord == 10)
        shift = shift + std::sqrt(3.0) * ext(2) / std::fabs(c.ct);
    else if (g.coord == 20)
        shift = shift +
                std::sqrt(3.0) * std::fmax(ext(1), ext(2)) / std::fabs(c.ct);
    else if (g.coord < 100)
        shift = shift +
                std::sqrt(3.0) * std::fmax(std::fmax(ext(0), ext(1)), ext(2));
    else shift = shift + g.xi[0][g.n[0]];
    return shift * 3;
}

// The ray of image point (px, py) (a local observer: angles): start pos,
// direction dir (towards the observer); returns its distance (1e99: at
// infinity)
RADMC_HD double camera_ray(const Camera &c,
    double                               px,
    double                               py,
    double                               pos[3],
    double                               dir[3]) {
    double x, y, z, dx = 0, dy = 0, dz = 1, xbk, ybk, zbk, distance = 1e99;
    if (c.local) {
        x = c.obs[0], y = c.obs[1], z = c.obs[2];
        if (c.proj == 1) { // the caller has checked px^2 + py^2 <= 10
            dx = -px, dy = -py;
            double dum = dx * dx + dy * dy;
            dum        = 1.0 / std::sqrt(dum + 1.0);
            dx = dx * dum, dy = dy * dum, dz = dum;
        } else {
            double dum = std::sqrt(px * px + py * py);
            if (dum > 0) {
                dx = -px / dum, dy = -py / dum, dz = std::cos(dum);
                dum = std::sin(dum);
                dx = dx * dum, dy = dy * dum;
            }
        }
        ybk = dy, zbk = dz;
        dy       = c.zcs * ybk - c.zsn * zbk;
        dz       = c.zsn * ybk + c.zcs * zbk;
        distance = c.shift;
        xbk = dx, ybk = dy;
        dx = c.cpa * xbk + c.spa * ybk;
        dy = -c.spa * xbk + c.cpa * ybk;
    } else {
        x = px, y = py, z = 0, xbk = x, ybk = y;
        x   = c.cpa * xbk + c.spa * ybk;
        y   = -c.spa * xbk + c.cpa * ybk;
        ybk = y, zbk = z;
        y   = c.ct * ybk - c.st * zbk;
        z   = c.st * ybk + c.ct * zbk;
        xbk = x, ybk = y;
        x = c.cph * xbk + c.sph * ybk;
        y = -c.sph * xbk + c.cph * ybk;
        x = x + c.pointing[0];
        y = y + c.pointing[1];
        z = z + c.pointing[2];
    }
    ybk = dy, zbk = dz;
    dy  = c.ct * ybk - c.st * zbk;
    dz  = c.st * ybk + c.ct * zbk;
    xbk = dx, ybk = dy;
    dx     = c.cph * xbk + c.sph * ybk;
    dy     = -c.sph * xbk + c.cph * ybk;
    pos[0] = x - c.shift * dx, pos[1] = y - c.shift * dy;
    pos[2] = z - c.shift * dz;
    dir[0] = dx, dir[1] = dy, dir[2] = dz;
    return distance;
}

// camera_set_ray_stars_pntsrc for an observer at infinity: the image
// position (px, py) of x (a star) and the ray from it (pos x, dir)
RADMC_HD void star_ray(const Camera &c,
    const double                    *x,
    double                          &px,
    double                          &py,
    double                           pos[3] = nullptr,
    double                           dir[3] = nullptr) {
    double xbk = 0, ybk = 0, zbk = 1, dx, dy, dz;
    dy = c.ct * xbk - c.st * zbk, dz = c.st * xbk + c.ct * zbk;
    xbk = 0, ybk = dy;
    dx = c.cph * xbk + c.sph * ybk, dy = -c.sph * xbk + c.cph * ybk;
    if (pos)
        for (int d = 0; d < 3; ++d) pos[d] = x[d];
    if (dir) dir[0] = dx, dir[1] = dy, dir[2] = dz;
    xbk = x[0] - c.pointing[0], ybk = x[1] - c.pointing[1];
    px  = c.cph * xbk - c.sph * ybk;
    py  = c.sph * xbk + c.cph * ybk;
    ybk = py, zbk = x[2] - c.pointing[2];
    py  = c.ct * ybk + c.st * zbk;
    xbk = px, ybk = py; // undo posang (bug fixed in Fortran too)
    px = c.cpa * xbk - c.spa * ybk;
    py = c.spa * xbk + c.cpa * ybk;
}

struct RectImage {
    int    nx, ny;
    double zoomx, zoomy, pdx, pdy; // camera_zoomcenter_x, _y; pixel size
    int    nrrefine;               // camera_nrrefine (< 1: no sub-pixels)
    double criterion;              // camera_refine_criterion
};

// camera_make_rect_image's counters and warning
struct RectStats {
    long long npixtot = 0, npixfine = 0, nstuck = 0;
    bool      warn    = false; // camera_warn_resolution
    bool      tauwarn = false; // tau > 1e14 tausurface (tausurf)
    long long nbadtau = 0;     // tausurf rays where Fortran stops (9223)
};

// Threads per ray for a level of n rays and nfr frequencies: a warp (32)
// from small frequencies if the rays fit in full resident threads, else
// from large; the default never (the host)
struct WarpRule {
    std::size_t full  = 0;
    int         small = 1 << 30, large = 1 << 30;
    int         lanes(std::size_t n, int nfr) const {
        return nfr >= (n <= full ? small : large) ? 32 : 1;
    }
};

// A call of camera_compute_one_pixel: the pixel, nrrefine, istar (-1:
// stars to count, 0 none, k one); pnt > 0: instead the ray of star pnt as
// a point source
struct SubPixel {
    double px, py, pdx, pdy;
    int    nrrefine = 0, istar = -1, pnt = 0;
};

// camera_compute_one_pixel's stars as spheres (with camera_incl_stars 1):
// the spheres on the host, camera_starsphere_nrpix
struct PixelStars {
    Spheres sp{};
    double  nrpix = 20;
    // camera_check_starsphere_in_pixel: star k's disc entirely inside the
    // pixel, or touching it (its roundness ignored)
    bool    in(const Camera &c, int k, const SubPixel &q, bool inside) const {
        const double rs = sp.s(0, k), px = q.px, py = q.py, dx = q.pdx,
                     dy = q.pdy;
        double       xs, ys;
        star_ray(c, &sp.s(1, k), xs, ys);
        if (inside)
            return xs > px - 0.5 * dx + rs && xs < px + 0.5 * dx - rs &&
                   ys > py - 0.5 * dy + rs && ys < py + 0.5 * dy - rs;
        return xs > px - 0.5 * dx - rs && xs < px + 0.5 * dx + rs &&
               ys > py - 0.5 * dy - rs && ys < py + 0.5 * dy + rs;
    }
};

// How a sub-pixel's intensity follows from its ray and its children (from
// first, n of them): 0 its ray; 1 the mean of 4; 2 its one child; 3 fac
// times its ray plus a quarter of its n children (a star's sub-pixels);
// 4 (1 - fac) times its ray plus fac times its child (the star's point
// source)
struct Combine {
    int    kind = 0, first = 0, n = 0;
    double fac = 0;
};

// The ray of each sub-pixel from intensity i0 (inu0..inu1, 0-based, of
// nfreq; (nfreq, f.ns)) into out (n, nfreq, f.ns); dxmin its celldxmin, stuck 1
// where Fortran would loop forever. lanes threads per ray, each every lanes-th
// frequency (32: a warp per ray; the same arithmetic per frequency).
template <class Exec>
void trace_pixels(Exec e,
    const Formal      &f,
    const Camera      &c,
    const SubPixel    *sp,
    std::size_t        n,
    int                nfreq,
    int                inu0,
    int                inu1,
    const double      *i0,
    double            *out,
    double            *dxmin,
    int               *stuck,
    int                lanes) {
    launch(
        e,
        n * lanes,
        RADMC_LAMBDA(std::size_t t) {
            const std::size_t p  = t / lanes;
            const int         l  = int(t % lanes);
            const std::size_t nf = nfreq;
            double            pos[3], dir[3], *in = out + p * nf * f.ns;
            const int         s    = sp[p].pnt - 1; // a star's point source
            double            dist = 1e99, x, y;
            if (s >= 0) star_ray(c, &f.spheres.s(1, s), x, y, pos, dir);
            else dist = camera_ray(c, sp[p].px, sp[p].py, pos, dir);
            for (int k = 0; k < f.ns; ++k)
                for (int i = inu0 + l; i <= inu1; i += lanes)
                    in[i + nf * k] = s < 0   ? i0[i + nf * k]
                                     : k > 0 ? 0
                                             : f.starlight(i, s);
            bool         st = false;
            const double dx =
                formal_trace(f, pos, dir, dist, inu0 + l, inu1, in, &st, lanes);
            if (l == 0) dxmin[p] = dx, stuck[p] = st;
        });
}

// Each sub-pixel k from its ray (out) and its children (child) by cb[k],
// summed as camera_compute_one_pixel sums them; ns Stokes components of
// nfreq
template <class Exec>
void combine_children(Exec e,
    const Combine         *cb,
    std::size_t            n,
    int                    nfreq,
    int                    ns,
    int                    inu0,
    int                    inu1,
    double                *out,
    const double          *child) {
    const std::size_t nr = std::size_t(nfreq) * ns; // per ray
    launch(
        e,
        n,
        RADMC_LAMBDA(std::size_t k) {
            const Combine b = cb[k];
            if (b.kind == 0) return;
            for (int m = 0; m < ns; ++m)
                for (int i = inu0 + nfreq * m; i <= inu1 + nfreq * m; ++i) {
                    const double *c = child + std::size_t(b.first) * nr + i;
                    double       &o = out[k * nr + i], s = 0;
                    const int     nc = b.kind == 1 ? 4 : b.n;
                    if (b.kind == 2) o = c[0];
                    else if (b.kind == 4) o = (1.0 - b.fac) * o + b.fac * c[0];
                    else {
                        for (int j = 0; j < nc; ++j) s = s + c[j * nr];
                        o = b.kind == 1 ? s * 0.25 : b.fac * o + s * 0.25;
                    }
                }
        });
}

// The image points h (camera_make_rect_image_sub's pixel centres, or
// camera_make_circ_image_sub's rings) with camera_compute_one_pixel's
// sub-pixeling (nrrefine < 1: none) and, with ps, its refinement around
// stars as spheres, a level at a time: every ray of a level, then (on the
// host) which sub-pixels get children, as Fortran decides; at the end
// their intensities, deepest level first. i0 (nfreq, f.ns) in e's memory;
// image (npoints, nfreq, f.ns) on the host, only inu0..inu1 written.
template <class Exec>
RectStats render_points(Exec e,
    const Formal            &f,
    const Camera            &c,
    Buffer<SubPixel>         h,
    int                      nrrefine,
    double                   criterion,
    int                      nfreq,
    int                      inu0,
    int                      inu1,
    const double            *i0,
    double                  *image,
    WarpRule                 warp = {},
    const PixelStars        *ps   = nullptr) {
    constexpr Space S = Exec::space;
    struct Level {
        Buffer<double, S>  out;
        Buffer<Combine, S> cb;
    };
    std::vector<Level> lv;
    const std::size_t  npix = h.size();
    RectStats          st;
    for (std::size_t p = 0; p < npix; ++p) h.data()[p].nrrefine = nrrefine;
    while (h.size()) {
        const std::size_t   n = h.size();
        Buffer<SubPixel, S> sp(n);
        Buffer<double, S>   dx(n), out(n * nfreq * f.ns);
        Buffer<int, S>      sk(n);
        Buffer<Combine, S>  cb(n);
        deep_copy(sp, h);
        trace_pixels(e,
            f,
            c,
            sp.data(),
            n,
            nfreq,
            inu0,
            inu1,
            i0,
            out.data(),
            dx.data(),
            sk.data(),
            f.mode == -1 ? 1 : warp.lanes(n, inu1 - inu0 + 1));
        Buffer<double>  hdx(n);
        Buffer<int>     hsk(n);
        Buffer<Combine> hcb(n);
        deep_copy(hdx, dx), deep_copy(hsk, sk);
        std::vector<SubPixel> next;
        for (std::size_t k = 0; k < n; ++k) {
            const SubPixel q  = h.data()[k];
            Combine       &b  = hcb.data()[k];
            b                 = {0, int(next.size()), 0, 0};
            st.nstuck        += hsk.data()[k];
            if (q.pnt) continue; // a point source: a ray, no pixel
            // its four children (x fastest), or child j of them
            auto child = [&](int j, int nr, int is) {
                return SubPixel{q.px + (j % 2 ? 0.25 : -0.25) * q.pdx,
                    q.py + (j / 2 ? 0.25 : -0.25) * q.pdy,
                    0.5 * q.pdx,
                    0.5 * q.pdy,
                    nr,
                    is};
            };
            const bool r = std::fmax(q.pdx, q.pdy) > hdx.data()[k] * criterion;
            st.npixtot++;
            if (r && q.nrrefine > 0) {
                b.kind = 1;
                for (int j = 0; j < 4; ++j)
                    next.push_back(child(j, q.nrrefine - 1, q.istar));
                continue;
            }
            if (r) st.warn = true;
            else st.npixfine++;
            if (!ps || q.istar == 0) continue;
            const double m  = std::fmax(q.pdx, q.pdy),
                         pi = 3.14159265358979323846264338328;
            if (q.istar > 0) { // one star: refine around it, down to nrpix
                const int k1 = q.istar - 1;
                if (m <= 2.0 * ps->sp.s(0, k1) / ps->nrpix) continue;
                if (q.nrrefine < 0 && ps->in(c, k1, q, true)) {
                    const double rs = ps->sp.s(0, k1);
                    b               = {4,
                        int(next.size()),
                        1,
                        pi * (rs * rs) / (q.pdx * q.pdy)};
                    next.push_back({q.px, q.py, q.pdx, q.pdy, 0, 0, q.istar});
                    continue;
                }
                b = {3, int(next.size()), 0, 1.0};
                for (int j = 0; j < 4; ++j) {
                    const SubPixel ch = child(j, q.nrrefine - 1, q.istar);
                    if (!ps->in(c, k1, ch, false)) continue;
                    next.push_back(ch), b.n++, b.fac = b.fac - 0.25;
                }
                continue;
            }
            int    ns = 0, is1 = 0; // count the stars, the smallest first
            double rmin = 1e99;
            for (int is = 0; is < ps->sp.n(); ++is)
                if (ps->in(c, is, q, false)) {
                    ns++;
                    if (ps->sp.s(0, is) < rmin)
                        is1 = is + 1, rmin = ps->sp.s(0, is);
                }
            if (!(m > 2.0 * rmin / ps->nrpix)) continue;
            if (ns == 1) {
                b.kind = 2;
                next.push_back({q.px, q.py, q.pdx, q.pdy, q.nrrefine, is1});
            } else if (ns > 1) {
                b.kind = 1;
                for (int j = 0; j < 4; ++j)
                    next.push_back(child(j, q.nrrefine - 1, -1));
            }
        }
        deep_copy(cb, hcb);
        lv.push_back({std::move(out), std::move(cb)});
        h = Buffer<SubPixel>(next.size());
        std::copy(next.begin(), next.end(), h.data());
    }
    for (std::size_t d = lv.size() - 1; d-- > 0;)
        combine_children(e,
            lv[d].cb.data(),
            lv[d].cb.size(),
            nfreq,
            f.ns,
            inu0,
            inu1,
            lv[d].out.data(),
            lv[d + 1].out.data());
    // into Fortran's layout
    const std::size_t nf = inu1 - inu0 + 1, nr = std::size_t(nfreq) * f.ns;
    Buffer<double, S> img(npix * nf * f.ns);
    double           *o = img.data();
    const double     *a = lv[0].out.data();
    launch(
        e,
        npix * nf * f.ns,
        RADMC_LAMBDA(std::size_t t) {
            const std::size_t p = t % npix, i = t / npix % nf,
                              k = t / npix / nf;
            o[t]                = a[p * nr + inu0 + i + std::size_t(nfreq) * k];
        });
    Buffer<double> hi(npix * nf * f.ns);
    deep_copy(hi, img);
    for (int k = 0; k < f.ns; ++k)
        std::memcpy(image + npix * (inu0 + std::size_t(nfreq) * k),
            hi.data() + npix * nf * k,
            npix * nf * sizeof(double));
    return st;
}

// The tau surface's depth at xyz: towards the observer from the plane
// through the pointing position across the line of sight, or for a local
// observer the distance from it (camera_dstop)
RADMC_HD double camera_depth(const Camera &c, const double *xyz) {
    if (c.local) {
        const double a = c.obs[0] - xyz[0], b = c.obs[1] - xyz[1],
                     d = c.obs[2] - xyz[2];
        return std::sqrt(a * a + b * b + d * d);
    }
    const double xbk = xyz[0] - c.pointing[0], ybk = xyz[1] - c.pointing[1];
    const double spy = c.sph * xbk + c.cph * ybk;
    return -c.st * spy + c.ct * (xyz[2] - c.pointing[2]);
}

// The pixel centres of a rectangular image
inline Buffer<SubPixel> pixel_centres(const RectImage &im) {
    Buffer<SubPixel> h(std::size_t(im.nx) * im.ny);
    for (std::size_t p = 0; p < h.size(); ++p) {
        const int ix = int(p % im.nx), iy = int(p / im.nx);
        h.data()[p] = {im.zoomx + (ix - (0.5 * (im.nx - 1))) * im.pdx,
            im.zoomy + (iy - (0.5 * (im.ny - 1))) * im.pdy,
            im.pdx,
            im.pdy};
    }
    return h;
}

// camera_make_rect_image_sub's tau surface (f.mode -3): at each pixel
// centre (no sub-pixels) a ray for the optical depth tau, then one that
// stops where it reaches tau - tausurface. image (nx, ny, nfreq) the depth
// of that point (camera_depth), xyz (nx, ny, nfreq, 3) its position; both
// -1e91 where the ray has no such point. The counters count both rays.
// Stokes components (as Fortran) not traced, nor written.
template <class Exec>
RectStats render_tausurf(Exec e,
    const Formal             &f,
    const Camera             &c,
    RectImage                 im,
    double                    tausurface,
    int                       nfreq,
    int                       inu0,
    int                       inu1,
    const double             *i0,
    double                   *image,
    double                   *xyz,
    WarpRule                  warp = {}) {
    constexpr Space        S = Exec::space;
    const Buffer<SubPixel> h = pixel_centres(im);
    const std::size_t      n = h.size(), nf = nfreq;
    Buffer<SubPixel, S>    sp(n);
    Buffer<double, S>      out(n * nf), ts(n * nf), st(3 * n * nf), dx(n);
    const int              lanes = warp.lanes(n, inu1 - inu0 + 1);
    Buffer<int, S>         sk(n), tw(n * lanes);
    deep_copy(sp, h);
    const SubPixel *q = sp.data();
    double         *o = out.data(), *t = ts.data(), *x = st.data();
    double         *dxm = dx.data();
    int            *skp = sk.data(), *twp = tw.data();
    launch(
        e,
        n * lanes,
        RADMC_LAMBDA(std::size_t k) {
            const std::size_t p = k / lanes;
            const int         l = int(k % lanes);
            double            pos[3], dir[3];
            double *in = o + p * nf, *tp = t + p * nf, *xp = x + 3 * p * nf;
            const double dist = camera_ray(c, q[p].px, q[p].py, pos, dir);
            for (int i = inu0 + l; i <= inu1; i += lanes)
                in[i] = i0[i], tp[i] = 1e91;
            bool s = false, w = false;
            formal_trace(f,
                pos,
                dir,
                dist,
                inu0 + l,
                inu1,
                in,
                &s,
                lanes,
                tp,
                xp);
            for (int i = inu0 + l; i <= inu1; i += lanes) {
                if (in[i] > 1e14 * tausurface) w = true;
                tp[i] = in[i] - tausurface, in[i] = i0[i];
                xp[3 * i] = xp[3 * i + 1] = xp[3 * i + 2] = -1e91;
            }
            const double d   = formal_trace(f,
                pos,
                dir,
                dist,
                inu0 + l,
                inu1,
                in,
                &s,
                lanes,
                tp,
                xp);
            bool         bad = false;
            for (int i = inu0 + l; i <= inu1; i += lanes) {
                in[i] =
                    xp[3 * i] == -1e91 ? -1e91 : camera_depth(c, xp + 3 * i);
                bad = bad || tp[i] == bad_taustop;
            }
            if (l == 0) dxm[p] = d, skp[p] = s;
            twp[k] = w + 2 * bad;
        });
    Buffer<double> ho(n * nf), hx(3 * n * nf), hdx(n);
    Buffer<int>    hsk(n), htw(n * lanes);
    deep_copy(ho, out), deep_copy(hx, st), deep_copy(hdx, dx);
    deep_copy(hsk, sk), deep_copy(htw, tw);
    RectStats r;
    for (std::size_t p = 0; p < n; ++p) {
        const bool fine =
            std::fmax(im.pdx, im.pdy) <= hdx.data()[p] * im.criterion;
        r.npixtot += 2, r.npixfine += fine ? 2 : 0, r.warn = r.warn || !fine;
        r.nstuck += hsk.data()[p];
        int any   = 0;
        for (int l = 0; l < lanes; ++l) any |= htw.data()[p * lanes + l];
        r.tauwarn = r.tauwarn || any & 1, r.nbadtau += any >> 1;
        for (int i = inu0; i <= inu1; ++i) {
            image[p + n * i] = ho.data()[p * nf + i];
            for (int d = 0; d < 3; ++d)
                xyz[p + n * (i + nf * d)] = hx.data()[3 * (p * nf + i) + d];
        }
    }
    return r;
}

// camera_make_rect_image_sub's pixels: image (nx, ny, nfreq, f.ns) as
// camera_rect_image_iquv
template <class Exec>
RectStats render_rect(Exec e,
    const Formal          &f,
    const Camera          &c,
    RectImage              im,
    int                    nfreq,
    int                    inu0,
    int                    inu1,
    const double          *i0,
    double                *image,
    WarpRule               warp = {},
    const PixelStars      *ps   = nullptr) {
    return render_points(e,
        f,
        c,
        pixel_centres(im),
        im.nrrefine,
        im.criterion,
        nfreq,
        inu0,
        inu1,
        i0,
        image,
        warp,
        ps);
}

} // namespace radmc
