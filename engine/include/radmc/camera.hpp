// The camera of an observer at infinity: camera_set_ray (camera module),
// with the same arithmetic, and the pixel loop of camera_make_rect_image
// without sub-pixeling (one ray per pixel). Not yet: the local observer.
#pragma once
#include <cmath>
#include <radmc/formal.hpp>
#include <radmc/launch.hpp>

namespace radmc {

struct Camera {
    double pointing[3];      // camera_pointing_position
    double cpa, spa, ct, st; // cos and sin of posang and theta
    double cph, sph;         // and of phi
    double shift;            // how far back rays start: camera_shift
};

// camera_set_ray's distance from the pointing position at which rays start
inline double
camera_shift(const RegularGrid &g, const Camera &c, double maxexterndist) {
    double shift = std::sqrt(c.pointing[0] * c.pointing[0] +
                             c.pointing[1] * c.pointing[1] +
                             c.pointing[2] * c.pointing[2]);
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

// The ray of image point (px, py): start pos, direction dir (towards the
// observer); its distance is infinite (1e99)
RADMC_HD void camera_ray(const Camera &c,
    double                             px,
    double                             py,
    double                             pos[3],
    double                             dir[3]) {
    double x = px, y = py, z = 0, xbk = x, ybk = y, zbk;
    x   = c.cpa * xbk + c.spa * ybk;
    y   = -c.spa * xbk + c.cpa * ybk;
    ybk = y, zbk = z;
    y   = c.ct * ybk - c.st * zbk;
    z   = c.st * ybk + c.ct * zbk;
    xbk = x, ybk = y;
    x         = c.cph * xbk + c.sph * ybk;
    y         = -c.sph * xbk + c.cph * ybk;
    x         = x + c.pointing[0];
    y         = y + c.pointing[1];
    z         = z + c.pointing[2];
    double dx = 0, dy = 0, dz = 1;
    ybk = dy, zbk = dz;
    dy  = c.ct * ybk - c.st * zbk;
    dz  = c.st * ybk + c.ct * zbk;
    xbk = dx, ybk = dy;
    dx     = c.cph * xbk + c.sph * ybk;
    dy     = -c.sph * xbk + c.cph * ybk;
    pos[0] = x - c.shift * dx, pos[1] = y - c.shift * dy;
    pos[2] = z - c.shift * dz;
    dir[0] = dx, dir[1] = dy, dir[2] = dz;
}

struct RectImage {
    int    nx, ny;
    double zoomx, zoomy, pdx, pdy; // camera_zoomcenter_x, _y; pixel size
};

// Every pixel's ray from intensity i0 (inu0..inu1, 0-based, of nfreq):
// image (nx, ny, nfreq) as Fortran's camera_rect_image_iquv(:, :, :, 1),
// dxmin (nx, ny) celldxmin of each ray, stuck (nx, ny) 1 where Fortran
// would loop forever. work: nx * ny * nfreq doubles. lanes threads per
// pixel, each every lanes-th frequency (32: a warp per ray; the same
// arithmetic per frequency, so the same result).
template <class Exec>
void render_rect(Exec e,
    const Formal     &f,
    const Camera     &c,
    RectImage         im,
    int               nfreq,
    int               inu0,
    int               inu1,
    const double     *i0,
    double           *image,
    double           *dxmin,
    int              *stuck,
    double           *work,
    int               lanes = 1) {
    const std::size_t npix = std::size_t(im.nx) * im.ny;
    launch(
        e,
        npix * lanes,
        RADMC_LAMBDA(std::size_t t) {
            const std::size_t p  = t / lanes;
            const int         l  = int(t % lanes);
            const int         ix = int(p % im.nx), iy = int(p / im.nx);
            const double px = im.zoomx + (ix - (0.5 * (im.nx - 1))) * im.pdx;
            const double py = im.zoomy + (iy - (0.5 * (im.ny - 1))) * im.pdy;
            double       pos[3], dir[3], *in = work + p * nfreq;
            camera_ray(c, px, py, pos, dir);
            for (int i = inu0 + l; i <= inu1; i += lanes) in[i] = i0[i];
            bool         s = false;
            const double dx =
                formal_trace(f, pos, dir, 1e99, inu0 + l, inu1, in, &s, lanes);
            if (l == 0) dxmin[p] = dx, stuck[p] = s;
            for (int i = inu0 + l; i <= inu1; i += lanes)
                image[p + npix * i] = in[i];
        });
}

} // namespace radmc
