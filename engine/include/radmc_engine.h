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

#ifdef __cplusplus
}
#endif

#endif
