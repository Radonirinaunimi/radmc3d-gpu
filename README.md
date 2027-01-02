<h1 align="center">RADMC3D-GPU</h1>

<p align="center">
<a href="https://github.com/Radonirinaunimi/radmc3d-gpu/actions/workflows/ci.yml"><img alt="tests" src="https://img.shields.io/github/actions/workflow/status/Radonirinaunimi/radmc3d-gpu/ci.yml?style=flat-square&label=tests"></a>
<img alt="Python 3.11+" src="https://img.shields.io/badge/python-3.11%2B-3776AB?style=flat-square&logo=python&logoColor=white">
<img alt="CUDA 12+" src="https://img.shields.io/badge/CUDA-12%2B%20(tested%2013)-76B900?style=flat-square&logo=nvidia&logoColor=white">
<img alt="GPUs" src="https://img.shields.io/badge/GPUs-A100%20%7C%20H100%2FGH200%20%7C%20RTX%2030--50-76B900?style=flat-square">
<img alt="Fortran 90 and C++20" src="https://img.shields.io/badge/languages-Fortran%2090%20%7C%20C%2B%2B20-734F96?style=flat-square&logo=fortran&logoColor=white">
<img alt="OpenMP and MPI" src="https://img.shields.io/badge/parallel-OpenMP%20%7C%20MPI-0A66C2?style=flat-square">
</p>

<p align="justify">
A fork of <a href="https://github.com/dullemond/radmc3d-2.0">RADMC-3D 2.0</a> (C. P. Dullemond et al.) that adds support for GPUs (CUDA) and MPI, to compute large numbers of models on supercomputers. RADMC-3D's Fortran code stays the reference: the new C++ engine reproduces it bit for bit on the CPU, and to within 10<sup>−12</sup> (in practice 10<sup>−16</sup>) on the GPU. Everything the engine does not handle yet runs in the Fortran code as before.
</p>

<div align="justify">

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

### Compiling for GPUs

The GPU backend is built with `-DRADMC_CUDA=ON`. It needs the CUDA toolkit with `nvcc` that supports C++20 (CUDA 12 or newer; tested with CUDA 13.0 and 13.2) and a host C++ compiler that `nvcc` accepts (tested with GCC 13 and 14). The executable still runs everything on the CPU unless a model asks for the GPU (see below), so one GPU build serves all models.

```sh
cmake -S . -B build-cuda -G Ninja -DRADMC_CUDA=ON
cmake --build build-cuda -j
```

- By default the code is compiled for six GPU generations (`CMAKE_CUDA_ARCHITECTURES` = `80 86 89 90 100 120`: A100, RTX 30xx/A40, RTX 40xx/L40, H100/GH200, B200, RTX 50xx), which takes a few minutes. For one machine, give only its GPU, e.g. `-DCMAKE_CUDA_ARCHITECTURES=80` for an A100 or `90` for an H100 or GH200. `nvidia-smi --query-gpu=name,compute_cap --format=csv` tells a GPU's compute capability (8.0 → `80`).
- The summary `cmake` prints at the end of the configure step shows the choice, e.g. `RADMC_CUDA : ON 80`.
- The GPU is not needed to build, only to run: build on a login node, run on a GPU node.

Options for the GPU build (and the tests), in addition to those above:

| Option | Default | Meaning |
|---|---|---|
| `RADMC_CUDA` | `OFF` | Build the CUDA backend of the engine |
| `CMAKE_CUDA_ARCHITECTURES` | `80 86 89 90 100 120` | The GPU generations to compile for |
| `RADMC_FMA` | `ON` (`OFF` with `BUILD_TESTING`) | Fused multiply-adds: a little faster. `OFF` makes the engine match the Fortran code bit for bit |
| `BUILD_TESTING` | `OFF` | Also build the C++ unit tests (downloads Catch2) |
| `RADMC_USERDEF_DEVICE` | (none) | A C++ header with the device hook `radmc_userdef_levelpop` (`lines_mode -2`; see `engine/include/radmc_engine.h`) |

**Choosing the backend.** A model chooses who does the work with the keyword `compute_backend` in its `radmc3d.inp`:

```text
compute_backend = cuda      # fortran (default), cpu (the engine with OpenMP) or cuda
```

The engine does the Monte Carlo runs (`mctherm`, `mcmono`, and the scattering for images), and images, spectra, SEDs and τ-surfaces, with dust, polarisation, free-free emission and molecular lines (LTE, LVG and escape-probability populations, Doppler catching). What it does not support yet is done by the Fortran code, and `radmc3d` prints a line starting with `compute_backend:` that says why. When the engine runs, the output shows where:

```text
 Compute backend: cuda, device 0 of 4: NVIDIA A100-SXM4-40GB (compute capability 8.0)
```

**Choosing the GPU.** A `radmc3d` process uses the first GPU it sees. To put it on another one, set `CUDA_VISIBLE_DEVICES`, e.g. `CUDA_VISIBLE_DEVICES=2 radmc3d image ...`. An MPI build takes the GPU given by the rank's number on its node (see [Running on several MPI ranks](#running-on-several-mpi-ranks)).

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

**Checking the GPU backend.** The same model, once with the Fortran code and once with the GPU, must give the same image. On a machine with a GPU, in `examples/run_simple_1` after the commands above:

```sh
mv image.out image_fortran.out
echo "compute_backend = cuda" >> radmc3d.inp
radmc3d image lambda 1000 incl 60 phi 30     # prints "Compute backend: cuda, device 0 of ..."
python -c "
import numpy as np
a, b = (np.loadtxt(f, skiprows=5) for f in ('image_fortran.out', 'image.out'))
print('max |difference| / max =', abs(a - b).max() / abs(a).max())"
```

The GPU's image differs from Fortran's at most in the last digits (the tests allow a relative difference of 10<sup>−12</sup>; typical is 10<sup>−16</sup>). With `compute_backend = cpu` instead, `image.out` is identical to Fortran's, byte for byte (`cmp image.out image_fortran.out`); this check needs no GPU.

### Running the tests

The regression tests run `radmc3d` on the example models and on small test models, with fewer photons (about 540 tests; a few minutes with `-n 8`). With [uv](https://docs.astral.sh/uv/), which installs their Python dependencies (`pytest`, `numpy`, `matplotlib`, `scipy`) into `.venv/`:

```sh
uv run --group test pytest tests/regression          # tests build/radmc3d
uv run --group test pytest tests/regression --radmc3d path/to/radmc3d -m spherical
```

On a GPU build, configure with `-DBUILD_TESTING=ON` (which also turns `RADMC_FMA` off, so that the bitwise comparisons hold), and run on a machine with a GPU:

```sh
cmake -S . -B build-cuda -G Ninja -DRADMC_CUDA=ON -DBUILD_TESTING=ON
cmake --build build-cuda -j
ctest --test-dir build-cuda                      # C++ unit tests of the engine, CPU and GPU
uv run --group test pytest tests/regression --radmc3d build-cuda/radmc3d -n 8                    # Fortran
uv run --group test pytest tests/regression --radmc3d build-cuda/radmc3d -n 8 --backend cpu      # engine, CPU
RADMC_TEST_GPUS=0,1,2,3 uv run --group test pytest tests/regression --radmc3d build-cuda/radmc3d -n 16 --backend cuda
```

`--backend` runs every model with that `compute_backend` and compares the results with Fortran's: bit for bit for `cpu`, to 10<sup>−12</sup> for `cuda`. `-n N` runs the tests in `N` processes (pytest-xdist); `RADMC_TEST_GPUS` spreads them over the GPUs listed. On a JURECA-DC node the three runs take 3, 3 and 9 minutes, and report `534 passed, 6 skipped` each.

## Running on JSC's JURECA-DC (and JUPITER)

A JURECA-DC GPU node has 4 NVIDIA A100 (40 GB) and 2 AMD EPYC 7742 (128 cores). Jobs go through Slurm, with the compute time charged to a project (`--account`); a GPU node-hour is charged as 128 core-hours. The compute nodes have no internet access: build on a login node (the unit tests' Catch2 is downloaded at configure time), and run in a job.

**Build** (on a login node, with the A100's architecture only):

```sh
module --force purge
module load Stages/2026 GCC/14.3.0 CUDA/13 CMake Ninja Python
cmake -S . -B build-cuda -G Ninja -DRADMC_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=80
cmake --build build-cuda -j 16
cmake --install build-cuda --prefix $HOME/radmc3d-gpu     # or anywhere on a shared file system
```

Load the same modules in the job scripts. For the tests, configure a second build directory with `-DBUILD_TESTING=ON`, and install the test packages into a virtual environment on the login node (e.g. `uv venv venv && uv pip install -p venv/bin/python pytest pytest-xdist numpy matplotlib scipy tqdm`).

**Check a build on a GPU node** (the development queue `dc-gpu-devel` starts quickly; `#SBATCH --disable-dcgm` is needed only for NVIDIA's profiler):

```bash
#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=dc-gpu-devel
#SBATCH --nodes=1
#SBATCH --gres=gpu:4
#SBATCH --time=00:30:00
#SBATCH --output=check_%j.log
module --force purge
module load Stages/2026 GCC/14.3.0 CUDA/13 CMake Ninja
nvidia-smi -L
B=build-test                                  # configured with -DRADMC_CUDA=ON -DBUILD_TESTING=ON
./$B/unit_tests | tail -2
for be in fortran cpu; do venv/bin/python -m pytest tests/regression --radmc3d $B/radmc3d --backend $be -q -n 32 & done
RADMC_TEST_GPUS=0,1,2,3 venv/bin/python -m pytest tests/regression --radmc3d $B/radmc3d --backend cuda -q -n 16 &
wait
```

**Use every GPU: one farm worker per GPU, on as many nodes as the job has.** Slurm starts one task per GPU; each task runs `radmc3d farm` as worker `$SLURM_PROCID` of `$SLURM_NTASKS` on the GPU with its number on the node, so the workers share the model list between them, whatever the number of nodes. The models need `compute_backend = cuda` in their `radmc3d.inp`.

```bash
#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=dc-gpu
#SBATCH --nodes=8                             # 32 GPUs
#SBATCH --ntasks-per-node=4                   # one worker per GPU
#SBATCH --cpus-per-task=32                    # the node's 128 cores shared by its 4 workers
#SBATCH --gres=gpu:4
#SBATCH --time=06:00:00
#SBATCH --output=farm_%j.log
module --force purge
module load Stages/2026 GCC/14.3.0 CUDA/13
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
srun --cpu-bind=cores bash -c 'CUDA_VISIBLE_DEVICES=$SLURM_LOCALID exec $HOME/radmc3d-gpu/bin/radmc3d farm models.txt $SLURM_PROCID $SLURM_NTASKS'
```

- `models.txt` lists one model per line (see [Running many models](#running-many-models)); for 10<sup>4</sup> model directories `model00001` ... : `for d in model*/; do echo "${d%/} image lambdarange 1358 1361.5 nlam 2000 npix 100 incl 30 phi 0"; done > models.txt`.
- A finished model is marked with `radmc3d_farm.done`, so a job that runs out of time can be submitted again and continues where it stopped.
- With short models (a few seconds each on the GPU), two workers per GPU keep it busier: `--ntasks-per-node=8 --cpus-per-task=16` and `CUDA_VISIBLE_DEVICES=$((SLURM_LOCALID % 4))`.
- Measured on one JURECA-DC node with a RADMCFlow line cube (2000 channels, 100 × 100 pixels): 8.7 s per model on one A100, and 2 100 models per node-hour with the farm.

**With the MPI build** (`-DRADMC_MPI=ON`, with an MPI module such as ParaStation MPI loaded at build and run time), `srun` starts the ranks directly, and each rank takes the GPU given by its rank on the node, with no `CUDA_VISIBLE_DEVICES`: `srun radmc3d farm models.txt` (each rank is a farm worker). For many separate models the build without MPI above is the better choice (see [Running on several MPI ranks](#running-on-several-mpi-ranks)).

**JUPITER** (once the project has access): a JUPITER Booster node has 4 NVIDIA GH200 (GPU architecture `90`) on 4 Grace CPUs (ARM, 288 cores in all). The same scripts apply, with the partition, account and modules of JUPITER, `-DCMAKE_CUDA_ARCHITECTURES=90`, a build made on JUPITER itself (its CPUs are ARM, not x86), and `--cpus-per-task=72`.

## Branches
Updates to RADMC-3D are done carefully. A major new features is typically first offered in a branch (git branch, in github, see the button that says 'master'; if you click on it, you will see other branches).

A branch of particular interest is `camera_openmp`, which is the OpenMP parallellization of the images and spectra, which was implemented by Patrick Sheehan. You are strongly encouraged to try out this branch and test it. If I do not receive bug reports within the coming months, I will merge this into the master branch.

Also a branch of particular interest is `unstruct`, in which unstructured grids are implemented (Delaunay, Voronoi or home-made). If you try this out, please let me know if it works correctly and well, and does not break earlier features of RADMC-3D (backward compatibility). There are likely to be still numerous bugs, so be careful. Once I am confident of this new feature, I will merge it into the master branch.

## News
Bugfix [20.08.2023] in OpenMP parallellization of Monte Carlo on a spherical 2D or 3D grid when using `setthreads X` with X>1. Please upgrade to version of date 20.08.2023 or later of the master branch.

## Website
For more information, please consult the website http://www.ita.uni-heidelberg.de/~dullemond/software/radmc-3d

</div>
