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
