"""Models per hour: one radmc3d process per model, or radmc3d farm.

    uv run bench/run_farm.py --radmcflow DIR --radmc3d build/radmc3d \\
        --models 32 --gpus 2 --workers 1 2 4 > farm.md

DIR holds a RADMCFlow model's line-cube inputs (as for run_baseline.py).
It is copied --models times; each copy makes the cube (COMMAND). With w
workers per GPU, w * gpus models run at a time, either as separate
processes (a pool that starts the next model when one ends) or as
w * gpus farm workers (worker k of n takes models k, k+n, ...). Every
process gets the cores divided among them. Prints a Markdown table.
"""

import argparse
import os
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

COMMAND = "image lambdarange 1358 1361.5 nlam 2000 npix 100 incl 30 phi 0"


def copies(src, root, n, backend):
    dirs = []
    for i in range(n):
        d = root / f"m{i:04d}"
        shutil.copytree(src, d)
        with open(d / "radmc3d.inp", "a") as f:
            f.write(f"compute_backend = {backend}\n")
        dirs.append(d)
    return dirs


def env(gpu):
    return {**os.environ, "CUDA_VISIBLE_DEVICES": str(gpu)}


def per_process(radmc3d, dirs, n, gpus, threads, command):
    """n processes at a time, process i on GPU i % gpus"""
    cmd = [radmc3d, *command.split(), "setthreads", str(threads)]

    def one(i):
        d = dirs[i]
        with open(d / "stdout.txt", "w") as out:
            subprocess.run(
                cmd, cwd=d, env=env(i % gpus), stdout=out, check=True
            )

    with ThreadPoolExecutor(n) as pool:
        list(pool.map(one, range(len(dirs))))


def farm(radmc3d, dirs, n, gpus, threads, root, command):
    """n farm workers, worker k on GPU k % gpus"""
    lines = [f"{d.name} {command} setthreads {threads}" for d in dirs]
    (root / "models.txt").write_text("\n".join(lines) + "\n")
    procs = [
        subprocess.Popen(
            [radmc3d, "farm", "models.txt", str(k), str(n)],
            cwd=root,
            env=env(k % gpus),
            stdout=subprocess.DEVNULL,
        )
        for k in range(n)
    ]
    assert all(p.wait() == 0 for p in procs)
    assert all((d / "radmc3d_farm.done").exists() for d in dirs)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--radmcflow", type=Path, required=True)
    p.add_argument("--radmc3d", type=Path, required=True)
    p.add_argument("--models", type=int, default=32)
    p.add_argument("--gpus", type=int, default=1)
    p.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4])
    p.add_argument("--backend", default="cuda")
    p.add_argument("--command", default=COMMAND)
    a = p.parse_args()
    radmc3d = str(a.radmc3d.resolve())
    print(f"{a.models} models, `{a.command}`, {a.gpus} GPU(s), {a.backend}\n")
    print("| workers per GPU | one process per model | farm | farm gain |")
    print("|---|---|---|---|")
    for w in a.workers:
        n = w * a.gpus
        threads = max(1, (os.cpu_count() or 1) // n)
        rate = {}
        for how in ("process", "farm"):
            with tempfile.TemporaryDirectory(dir=Path.cwd()) as t:
                root = Path(t)
                dirs = copies(a.radmcflow, root, a.models, a.backend)
                t0 = time.perf_counter()
                if how == "process":
                    per_process(radmc3d, dirs, n, a.gpus, threads, a.command)
                else:
                    farm(radmc3d, dirs, n, a.gpus, threads, root, a.command)
                rate[how] = a.models / (time.perf_counter() - t0) * 3600
        gain = rate["farm"] / rate["process"]
        print(
            f"| {w} | {rate['process']:.0f} models/h | "
            f"{rate['farm']:.0f} models/h | {gain:.2f}× |",
            flush=True,
        )


if __name__ == "__main__":
    main()
