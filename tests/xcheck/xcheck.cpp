// The engine's side of the Fortran cross-checks (xcheck_*.f90).
#include "model.hpp"

extern "C" int xcheck_locate(double x, double y, double z) {
    return radmc::model().grid.locate(x, y, z);
}

extern "C" double xcheck_volume(int id) {
    return radmc::model().grid.volume(id);
}
