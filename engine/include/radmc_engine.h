/* C interface of the RADMC-3D engine, called from src/bridge. */
#ifndef RADMC_ENGINE_H
#define RADMC_ENGINE_H

#ifdef __cplusplus
extern "C" {
#endif

/* Version of this interface. Callers pass the one they were built with,
   so that a mismatch fails cleanly instead of crashing. */
#define RADMC_ENGINE_ABI 1

enum { RADMC_BACKEND_CPU = 1, RADMC_BACKEND_CUDA = 2 };

/* Starts the engine with the given backend, for the rest of the process.
   Writes a one-line description of the backend, or the error, to msg (at
   most len bytes, null-terminated). Returns 0 on success. */
int radmc_engine_init(int abi, int backend, char *msg, int len);

/* Copies a regular grid (amr_style = 0) into the engine: coordinate system
   (igrid_coord), cells per dimension, which dimensions are cyclic (0/1) and
   the n[d] + 1 cell interfaces of each dimension. Returns 0 on success. */
int radmc_engine_set_regular_grid(int coord,
    const int                         n[3],
    const int                         cyclic[3],
    const double                     *xi0,
    const double                     *xi1,
    const double                     *xi2);

#ifdef __cplusplus
}
#endif

#endif
