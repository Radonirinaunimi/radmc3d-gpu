# RADMC-3D Version 2.0

## Introduction
RADMC-3D is a tool for astrophysical research. It computes the observational appearance of an astrophysical object on the sky of the observer. It solves the non-local radiative transfer problem of dusty media, including thermal radiative transport and scattering. 

For a very long time (from its inception in 2007 to 2020) it had a version number smaller than 1, because it contained numerous modes and features that were still experimental. The latest (and longest lasting) version was 0.41. But it was high time to make a new version. I decided to skip version 1, because that would give the impression that the code is still new. So we go straight to version 2.

Compared to version 0.41, the new version 2.0 is not very different. The basic Fortran-90 code is still the same. This means that you can use version 2.0 without having to worry that the new version has potential new bugs that were introduced since 0.41. Having said that: it does not mean that verion 2.0 is bug-free. 

What is new in version 2.0 is some of the Python front- and back-end. I also removed old stuff that is no longer necessary. And in version 2.0 IDL front/back-end is no longer supported (if you don't know what IDL is, no need to worry). 

## How to use RADMC-3D
To learn what can be done with RADMC-3D and how to use it, please consult the extensive manual in the directory `manual/`. This manual is written using Sphinx, and therefore has a latex version (`manual/sphinx/_build/latex/radmc3d.pdf`) and an HTML version (`manual/sphinx/_build/html/index.html`).

Simple example models are found in the `examples/` directory. The README files in these directories explain how to run the models.

## Compiling and testing

RADMC-3D needs a Fortran 90 compiler (e.g. `gfortran`), optionally with OpenMP, and CMake ≥ 3.24 (Ninja is recommended but optional). The example models need Python 3 with `numpy` (and `matplotlib` for plotting).

Build outside the source tree, from the top directory of the repository:

```sh
cmake -S . -B build -G Ninja      # configure: Release (-O2), OpenMP on
cmake --build build -j            # build: creates build/radmc3d
cmake --install build --prefix ~  # optional: installs ~/bin/radmc3d and ~/bin/python/radmc3d_tools
```

`cmake --install` copies the executable, so run it again after rebuilding. Leave out `-G Ninja` if you don't have Ninja.

Options are given at configure time as `-D<option>=<value>`:

| Option | Default | Meaning |
|---|---|---|
| `RADMC_OPENMP` | `ON` | Build the OpenMP-parallel version (`OFF`: serial) |
| `RADMC_MPI` | `OFF` | Build for several MPI ranks (`mpirun -n N radmc3d`): see [Running on several MPI ranks](#running-on-several-mpi-ranks) |
| `RADMC_BOUNDS_CHECK` | `OFF` | Runtime array bounds checking, useful with `-DCMAKE_BUILD_TYPE=Debug` |
| `RADMC_USERDEF_FILE` | `src/userdef_module.f90` | The `userdef_module.f90` to compile in (see below) |
| `CMAKE_BUILD_TYPE` | `Release` | `Release` uses `-O2`. `Debug` uses `-g` |

Models with their own `userdef_module.f90` (e.g. `examples/run_simple_1_userdef/`) need their own build of `radmc3d`. Point `RADMC_USERDEF_FILE` to the model's file, and use a separate build directory per model. The example scripts call `./radmc3d`, so link it into the model directory:

```sh
cd examples/run_simple_1_userdef
cmake -S ../.. -B build -DRADMC_USERDEF_FILE=$PWD/userdef_module.f90
cmake --build build -j
ln -sf build/radmc3d radmc3d
./radmc3d mctherm
```

### Running on several MPI ranks

With `-DRADMC_MPI=ON`, `radmc3d` can run as one MPI job over several processes (ranks), on one or more nodes. CMake needs an MPI library with its C++ compiler wrapper (e.g. Open MPI, MPICH, Intel MPI or ParaStation MPI). The Fortran code is compiled as usual, without `mpif90`.

```sh
cmake -S . -B build-mpi -G Ninja -DRADMC_MPI=ON
cmake --build build-mpi -j
mpirun -n 4 build-mpi/radmc3d mctherm
```

- Every rank reads the input files. Only rank 0 prints and writes files, so the output is that of one `radmc3d` with one extra line, `MPI ranks: 4`. For now each command still runs on rank 0 alone; spreading the Monte Carlo over the ranks follows.
- With GPUs, start one rank per GPU. Each rank uses the GPU given by its rank on the node: the ranks on a node with 4 GPUs take GPUs 0, 1, 2 and 3.
- `radmc3d child` (commands on standard input) runs on one rank only, and stops with an error on more.

**Use two builds: one without MPI, one with it.** An MPI build calls `MPI_Init` every time it starts, also when it runs without `mpirun`. That start-up costs time on every run, whatever the model:

| MPI library | MPI build, no `mpirun` | `mpirun -n 1` | build without MPI |
|---|---|---|---|
| Open MPI 4.1 (Linux) | 1.7 s | 1.2 s | 0.01 s |
| Open MPI 5.0 (macOS) | 0.04 s | 0.06 s | 0.01 s |

Open MPI 4 also starts a helper process (`orted`) for each run, which counts against the process limits of shared machines and containers. So:

- **Many separate models** (parameter studies, pipelines that call `radmc3d` once per model): use the build **without** MPI (the default, `RADMC_MPI=OFF`), and run the models side by side, best with `radmc3d farm` (see [Running many models](#running-many-models)).
- **One large model** spread over several GPUs or nodes: use the MPI build under `mpirun` or `srun`.

Install them under different prefixes, so that the two `radmc3d` executables do not overwrite each other:

```sh
cmake -S . -B build     -G Ninja                && cmake --build build -j     && cmake --install build     --prefix ~/radmc3d
cmake -S . -B build-mpi -G Ninja -DRADMC_MPI=ON && cmake --build build-mpi -j && cmake --install build-mpi --prefix ~/radmc3d-mpi
```

Then `~/radmc3d/bin/radmc3d` is the build without MPI, and `~/radmc3d-mpi/bin/radmc3d` the MPI build. The `RADMC_MPI` line of the summary that `cmake` prints when it configures (e.g. `RADMC_MPI : ON 3.1`) tells which one a build directory holds.

If `mpirun` hangs before printing anything, even `mpirun -n 1 hostname`, the hardware probe of Open MPI (hwloc) may be waiting for an X display: a service on a TCP port 6000–6009 that does not answer. `export HWLOC_COMPONENTS=-gl` turns that probe off.

### Running many models

`radmc3d farm models.txt` runs a list of models in one process, so that the process, MPI and the GPU start once rather than once per model. Each line of `models.txt` is a model's directory (relative to where `radmc3d` starts) and its commands:

```text
# directory   commands
model0001     image iline 2 widthkms 5 linenlam 100
model0002     calcpop writepop
```

- Each model runs as `cd model0001; radmc3d image iline 2 ...` would and writes the same files. What it prints goes to `radmc3d.out` in its directory; the screen gets a line when a model starts and when it is done.
- `radmc3d farm models.txt k n` is worker `k` of `n` (`k` = 0 to `n`−1): it takes the models `k`, `k+n`, `k+2n`, ... Start several workers per GPU, e.g. `CUDA_VISIBLE_DEVICES=0 radmc3d farm models.txt 0 4 &` up to `3 4`. Under `mpirun` (MPI build), each rank is such a worker on its own GPU.
- A finished model gets a file `radmc3d_farm.done` and is skipped when the farm runs again. A model whose input makes `radmc3d` stop ends the farm: fix it and run the farm again.

### Checking a build

The quickest check is to run the simplest example model (this is also the manual's quick start):

```sh
cd examples/run_simple_1
python problem_setup.py                      # writes the input files
radmc3d mctherm                              # thermal Monte Carlo -> dust_temperature.dat
radmc3d image lambda 1000 incl 60 phi 30     # image at 1 mm -> image.out
```

`radmc3d` returns exit status 0 even when it stops with an error, so look at its output for lines with `ERROR`, and check that the output files were written. Results of the thermal Monte Carlo run differ slightly between runs with more than one OpenMP thread, because the threads take photons in a different order. With a serial build, the same inputs give identical output files.

### Running the tests

The regression tests run `radmc3d` on 13 of the example models, with fewer photons (about 30 s in total). With [uv](https://docs.astral.sh/uv/), which installs their Python dependencies (`pytest`, `numpy`, `matplotlib`, `scipy`) into `.venv/`:

```sh
uv run --group test pytest tests/regression          # tests build/radmc3d
uv run --group test pytest tests/regression --radmc3d path/to/radmc3d -m spherical
```

## Branches
Updates to RADMC-3D are done carefully. A major new features is typically first offered in a branch (git branch, in github, see the button that says 'master'; if you click on it, you will see other branches).

A branch of particular interest is `camera_openmp`, which is the OpenMP parallellization of the images and spectra, which was implemented by Patrick Sheehan. You are strongly encouraged to try out this branch and test it. If I do not receive bug reports within the coming months, I will merge this into the master branch.

Also a branch of particular interest is `unstruct`, in which unstructured grids are implemented (Delaunay, Voronoi or home-made). If you try this out, please let me know if it works correctly and well, and does not break earlier features of RADMC-3D (backward compatibility). There are likely to be still numerous bugs, so be careful. Once I am confident of this new feature, I will merge it into the master branch.

## News
Bugfix [20.08.2023] in OpenMP parallellization of Monte Carlo on a spherical 2D or 3D grid when using `setthreads X` with X>1. Please upgrade to version of date 20.08.2023 or later of the master branch.

## Website
For more information, please consult the website http://www.ita.uni-heidelberg.de/~dullemond/software/radmc-3d
