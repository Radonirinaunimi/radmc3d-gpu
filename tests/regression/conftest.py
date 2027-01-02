import functools
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
BACKEND = "fortran"  # compute_backend of every model, set by --backend


def pytest_addoption(parser):
    parser.addoption(
        "--radmc3d",
        default=os.environ.get("RADMC3D", ROOT / "build" / "radmc3d"),
        help="radmc3d executable to test (default: $RADMC3D or build/radmc3d)",
    )
    parser.addoption(
        "--backend",
        default="fortran",
        choices=["fortran", "cpu", "cuda"],
        help="compute_backend to run all models with (default: fortran)",
    )


def pytest_configure(config):
    global BACKEND
    BACKEND = config.getoption("--backend")
    # pytest-xdist worker gw<i> on GPU i mod len(RADMC_TEST_GPUS), e.g. "0,1"
    gpus = os.environ.get("RADMC_TEST_GPUS", "").split(",")
    worker = os.environ.get("PYTEST_XDIST_WORKER", "")
    if gpus[0] and worker.startswith("gw"):
        os.environ["CUDA_VISIBLE_DEVICES"] = gpus[int(worker[2:]) % len(gpus)]
    # Share the cores between the workers: thousands of OpenBLAS and OpenMP
    # threads exhaust the process limit and crash programs at random. The
    # cores this process may use: a machine can show more (CPU quotas)
    if worker:
        n = int(os.environ.get("PYTEST_XDIST_WORKER_COUNT", "1"))
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        os.environ["OMP_NUM_THREADS"] = str(max(1, PROCS // n))
    markers = (
        "fortran stats mctherm image sed lines scattering polarization "
        "multispecies spherical amr layers thermbc userdef"
    )
    for m in markers.split():
        config.addinivalue_line("markers", m)


@pytest.fixture(scope="session")
def radmc3d(request):
    exe = Path(request.config.getoption("--radmc3d")).resolve()
    if not exe.is_file():
        pytest.exit(f"radmc3d not found: {exe} (build it or pass --radmc3d)")
    return exe


# The processors this process may use (radmc3d counts those on Linux)
PROCS = len(
    getattr(os, "sched_getaffinity", lambda _: range(os.cpu_count()))(0)
)


@functools.cache
def openmp(exe):
    """Whether radmc3d exe takes setthreads (an OpenMP build)."""
    with tempfile.TemporaryDirectory() as d:
        r = subprocess.run([exe, "setthreads", "1"], cwd=d, capture_output=True)
    return b"option setthreads" not in r.stdout


def run(args, cwd, check=False, **kw):
    """args in cwd; without OpenMP setthreads n is dropped (one thread),
    with it n is at most the processors (radmc3d stops above that)."""
    args = [str(a) for a in args]
    if "setthreads" in args:
        i = args.index("setthreads")
        if not openmp(args[0]):
            args = args[:i] + args[i + 2 :]
        else:
            args[i + 1] = str(min(int(args[i + 1]), PROCS))
    r = subprocess.run(args, cwd=cwd, capture_output=True, text=True, **kw)
    assert not check or r.returncode == 0, (
        f"{r.stdout[-3000:]}{r.stderr[-3000:]}"
    )
    return r


def prepare(model, d, **inp):
    """Copy an examples/ model to d, run its setup, then override keys of
    radmc3d.inp, e.g. prepare(model, d, nphot=10_000, iseed=-1)."""
    if BACKEND != "fortran":
        inp = {"compute_backend": BACKEND, **inp}
    shutil.copytree(ROOT / "examples" / model, d)
    py = ROOT / "python"  # radmc3d_tools imports its modules by bare name
    path = [py / "radmc3dPy", py, py / "radmc3d_tools"]
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(map(str, path))}
    run([sys.executable, "problem_setup.py"], d, check=True, env=env)
    f = d / "radmc3d.inp"
    lines = [
        line
        for line in f.read_text().splitlines()
        if line.split("=")[0].strip() not in inp
    ]
    lines += [f"{k} = {v}" for k, v in inp.items()]
    f.write_text("\n".join(lines) + "\n")
    return d


def userdef_build(src, build, device=None):
    """radmc3d with the model's own userdef_module.f90 compiled in, without
    FMA (as the test builds, so its images are Fortran's bytes), and with
    the C++ device hooks of the header device"""
    cuda = f"-DRADMC_CUDA={'ON' if BACKEND == 'cuda' else 'OFF'}"
    u = [f"-DRADMC_USERDEF_FILE={src}"]
    if device:
        u.append(f"-DRADMC_USERDEF_DEVICE={device}")
    run(
        ["cmake", "-S", ROOT, "-B", build, *u, cuda, "-DRADMC_FMA=OFF"],
        ROOT,
        check=True,
    )
    run(["cmake", "--build", build, "-j"], ROOT, check=True)
    return build / "radmc3d"


def thicken(d, f):
    """The dust densities of the model in d times f."""
    if f == 1:
        return
    t = (d / "dust_density.inp").read_text().split()
    rho = [repr(f * float(r)) for r in t[3:]]
    (d / "dust_density.inp").write_text("\n".join([*t[:3], *rho]) + "\n")
