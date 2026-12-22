// Regular grid (amr_style = 0): cell volumes and point location, computed as
// amr_module.f90 and ioput_module.f90 do it.
#pragma once

#include <cmath>
#include <radmc/core.hpp>

namespace radmc {

// Cell j (0-based) of the n cells between the n + 1 increasing interfaces xi
// with xi[j] < x <= xi[j + 1]; -1 below, n above. This is what amrhunt
// returns by bisection (it may differ for x exactly on an interface when it
// starts from a valid guess).
RADMC_HD int find_cell(const double *xi, int n, double x) {
    int lo = 0, hi = n + 2; // 1-based, as in amrhunt
    while (hi - lo > 1) {
        int m = (hi + lo) / 2;
        if (x > xi[m - 1]) lo = m;
        else hi = m;
    }
    return lo - 1;
}

// Cell id = ix + n[0] * (iy + n[1] * iz), 0-based: Fortran's cell index
// ix + (iy-1)*nx + (iz-1)*nx*ny (amr_regular_get_ixyz) minus 1.
struct RegularGrid {
    int             coord;     // igrid_coord: < 100 Cartesian (10: 1-D plane-
                               // parallel, 20: 2-D pencil), 100-199 spherical
    int             n[3];      // cells per dimension
    bool            cyclic[3]; // amr_cyclic_xyz (phi, if it covers 0 to 2 pi)
    const double   *xi[3];     // n[d] + 1 interfaces: x, y, z or r, theta, phi

    RADMC_HD double volume(int id) const { // compute_cellvolumes_amr
        int    i[3] = {id % n[0], id / n[0] % n[1], id / (n[0] * n[1])};
        double a[3], b[3];
        for (int d = 0; d < 3; ++d) {
            a[d] = xi[d][i[d]];
            b[d] = xi[d][i[d] + 1];
        }
        if (coord >= 100)
            return (1.0 / 3.0) * (b[0] * b[0] * b[0] - a[0] * a[0] * a[0]) *
                   (std::cos(a[1]) - std::cos(b[1])) * (b[2] - a[2]);
        if (coord == 10) return b[2] - a[2];
        if (coord == 20) return (b[1] - a[1]) * (b[2] - a[2]);
        return (b[0] - a[0]) * (b[1] - a[1]) * (b[2] - a[2]);
    }

    // Cell containing the Cartesian point (x, y, z), or -1 outside the grid:
    // amr_findcellindex_general with amr_xyz_to_rthphi and amr_findbasecell.
    RADMC_HD int locate(double x, double y, double z) const {
        double p[3] = {x, y, z};
        if (coord >= 100) {
            const double pi     = 3.14159265358979323846264338328;
            const double pihalf = 1.57079632679489661923132169164;
            const double twopi  = 6.28318530717958647692528676656;
            p[0]                = std::sqrt(x * x + y * y + z * z);
            p[1] = z == 0 ? pihalf : std::acos(z / (p[0] + 1e-199));
            if (x == 0) p[2] = y >= 0 ? pihalf : 3 * pihalf;
            else {
                p[2] = std::atan(y / x);
                if (x < 0) p[2] += pi;
                else if (y < 0) p[2] += twopi;
            }
            if (p[1] == pihalf) p[1] = pihalf - 1e-8; // only for cell search
        }
        int i[3];
        for (int d = 0; d < 3; ++d) {
            i[d] = find_cell(xi[d], n[d], p[d]);
            if (i[d] < 0 || i[d] >= n[d]) {
                if (!cyclic[d]) return -1;
                i[d] = i[d] < 0 ? n[d] - 1 : 0;
            }
        }
        return i[0] + n[0] * (i[1] + n[1] * i[2]);
    }
};

} // namespace radmc
