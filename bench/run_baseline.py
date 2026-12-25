"""CPU baseline of radmc3d: wall-clock time per phase on large grids.

    uv run --group test bench/run_baseline.py --threads 48 > baseline.md

With --radmcflow DIR also the case radmcflow: a RADMCFlow model (W-1), its
inputs copied from DIR (the lines/cube directory of a radmcflow_pipeline
run); its continuum image until the line cube is on the engine. --backend
sets compute_backend.

Prints a Markdown table. "MC" is the time of the Monte Carlo photon loop
as radmc3d prints it ("Elapsed time", OpenMP builds only); "rest" is the
remainder of the command (reading input, setup, ray tracing).
"""

import argparse
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MCTHERM = "mctherm"
# name: (example model, grid sizes set in its problem_setup.py, commands)
MODELS = {
    "cartesian": (
        "run_simple_1",
        {"nx": 128, "ny": 128, "nz": 128},
        [MCTHERM, "image lambda 10 incl 60 npix 256"],
    ),
    # 2-D axisymmetric: this setup always writes one phi cell, and it writes
    # theta with 7 digits, too few for radmc3d to see pi/2 if ntheta > 128.
    # At 10 micron the image includes the scattering Monte Carlo; "sloppy"
    # keeps the sub-pixeling of this fine grid to seconds.
    "spherical": (
        "run_ppdisk_simple_1",
        {"nr": 8192, "ntheta": 128},
        [MCTHERM, "image lambda 10 incl 60 npix 256 sloppy"],
    ),
    # Full sub-pixeling: its cost grows steeply with nr (16 s at nr = 256)
    "subpixel": (
        "run_ppdisk_simple_1",
        {"nr": 256, "ntheta": 128},
        [MCTHERM, "image lambda 1000 incl 60 npix 64"],
    ),
}
RADMCFLOW = [MCTHERM, "image lambda 1360 incl 30 phi 0 npix 100 noline"]


def setup(model, grid, d, nphot):
    shutil.copytree(ROOT / "examples" / model, d)
    script = (d / "problem_setup.py").read_text()
    for k, v in grid.items():
        script = re.sub(rf"(?m)^{k}\s*=\s*\d+", f"{k} = {v}", script)
    (d / "problem_setup.py").write_text(script)
    env = {**os.environ, "PYTHONPATH": str(ROOT / "python" / "radmc3dPy")}
    subprocess.run(
        [sys.executable, "problem_setup.py"],
        cwd=d,
        env=env,
        check=True,
        capture_output=True,
    )
    inp = d / "radmc3d.inp"
    lines = [
        line
        for line in inp.read_text().splitlines()
        if line.split("=")[0].strip() not in ("nphot", "nphot_scat")
    ]
    inp.write_text(
        "\n".join(lines + [f"nphot = {nphot}", f"nphot_scat = {nphot}"]) + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--radmc3d", default=ROOT / "build" / "radmc3d", type=Path)
    p.add_argument("--threads", default=os.cpu_count(), type=int)
    p.add_argument("--nphot", default=1_000_000, type=int)
    p.add_argument("--backend", default="fortran")
    p.add_argument("--radmcflow", type=Path)
    p.add_argument("--cases", nargs="+", help="default: all")
    a = p.parse_args()
    exe = a.radmc3d.resolve()
    models = dict(MODELS)
    if a.radmcflow:
        models["radmcflow"] = (a.radmcflow.resolve(), {}, RADMCFLOW)

    print(
        f"{platform.platform()}, {os.cpu_count()} CPUs, {a.threads} threads,"
        f" {a.nphot:.0e} photons, {exe}, compute_backend {a.backend}\n"
    )
    print("| model | cells | command | total s | MC s | rest s | photons/s |")
    print("|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for name, (model, grid, commands) in models.items():
            if a.cases and name not in a.cases:
                continue
            d = Path(tmp) / name
            if grid:
                setup(model, grid, d, a.nphot)
            else:  # its own inputs and nphot
                d.mkdir()
                for f in model.iterdir():
                    if f.is_file():
                        shutil.copy(f, d)
            with open(d / "radmc3d.inp", "a") as f:
                f.write(f"compute_backend = {a.backend}\n")
            for cmd in commands:
                out = "dust_temperature" if cmd == MCTHERM else "image"
                t = time.perf_counter()
                r = subprocess.run(
                    [exe, *cmd.split(), "setthreads", str(a.threads)],
                    cwd=d,
                    capture_output=True,
                    text=True,
                )
                total = time.perf_counter() - t
                # radmc3d can stop with exit status 0 and without "ERROR"
                if r.returncode or not list(d.glob(out + ".*")):
                    sys.exit(f"{name}: {cmd} failed:\n{r.stdout[-2000:]}")
                mc = sum(
                    map(float, re.findall(r"Elapsed time:\s*(\S+)", r.stdout))
                )
                rate = f"{a.nphot / mc:.3g}" if mc and grid else "-"
                g = (d / "amr_grid.inp").read_text().splitlines()[5]
                cells = math.prod(map(int, g.split()))
                print(
                    f"| {name} {Path(model).name} | {cells:.3g} |"
                    f" `{cmd}` | {total:.1f} | {mc:.1f} | {total - mc:.1f}"
                    f" | {rate} |",
                    flush=True,
                )


if __name__ == "__main__":
    main()
