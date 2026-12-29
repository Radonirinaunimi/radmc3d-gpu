"""radmc3d on several MPI ranks (RADMC_MPI): the same files as on one."""

import filecmp
import functools
import os
import shutil
import subprocess

import conftest
import pytest
from conftest import PROCS, prepare, run
from test_mono import mono_inputs

pytestmark = pytest.mark.fortran
RANKS = min(4, PROCS)


@functools.cache
def mpirun(radmc3d):
    """mpirun with its options, or skip: no MPI, or radmc3d without it."""
    exe = shutil.which("mpirun") or shutil.which("mpiexec")
    if not exe:
        pytest.skip("no mpirun")
    ver = subprocess.run([exe, "--version"], capture_output=True, text=True)
    cmd = [exe, "-n", str(RANKS)]
    if "Open MPI" in ver.stdout + ver.stderr:  # also on few cores, as root
        cmd.insert(1, "--oversubscribe")
        os.environ["OMPI_ALLOW_RUN_AS_ROOT"] = "1"
        os.environ["OMPI_ALLOW_RUN_AS_ROOT_CONFIRM"] = "1"
    r = subprocess.run([*cmd, radmc3d], capture_output=True, text=True)
    if "MPI ranks:" not in r.stdout:
        pytest.skip("radmc3d built without MPI (RADMC_MPI)")
    return cmd


# Runs ranks > 0 in their own copy of ../inputs: what they write shows
RANK_SH = """#!/bin/sh
r=${OMPI_COMM_WORLD_RANK:-${PMI_RANK:-0}}
if [ "$r" != 0 ]; then cp -R ../inputs "../rank$r" && cd "../rank$r"; fi
exec "$@"
"""


def same_files(a, b):
    """Directories a and b hold the same files, byte for byte."""
    f = sorted(os.listdir(a))
    assert f == sorted(os.listdir(b))
    assert filecmp.cmpfiles(a, b, f, shallow=False)[0] == f


CASES = {
    "mctherm": ("run_simple_1", None, "mctherm"),
    "image": ("run_simple_1", None, "mctherm", "image lambda 10 npix 32"),
    "mcmono": ("run_simple_2_scatiso", mono_inputs, "mcmono"),
    "scattering": ("run_simple_2_scatiso", mono_inputs, "image lambda 0.5"),
}


@pytest.mark.parametrize("case", CASES)
def test_ranks_write_what_one_writes(radmc3d, tmp_path, case):
    """mpirun -n 4 radmc3d: the same files (bytes) as one radmc3d; only
    rank 0 prints and writes (the others run in copies that stay as they
    were). Not the bytes on cuda: its thermal MC (T updated as photons are
    absorbed) depends on the photons' order even in one process."""
    model, inputs, *commands = CASES[case]
    cmd = mpirun(radmc3d)
    d, keys = {}, dict(nphot=10_000, nphot_scat=10_000, tally_mode="fixed")
    for n in ("one", "ranks"):  # fixed: the same on a GPU in any order
        d[n] = prepare(model, tmp_path / n, **keys)
        if inputs:
            inputs(d[n])
    sh = tmp_path / "rank.sh"
    sh.write_text(RANK_SH)
    sh.chmod(0o755)
    for c in commands:
        c = c.split()
        shutil.copytree(d["ranks"], tmp_path / "inputs", dirs_exist_ok=True)
        one = run([radmc3d, *c], d["one"], check=True).stdout
        out = run([*cmd, sh, radmc3d, *c], d["ranks"], check=True).stdout
        assert out.count("WELCOME TO RADMC-3D") == 1
        assert f"MPI ranks:{RANKS:13d}" in out
        assert len(out.splitlines()) == len(one.splitlines()) + 1
        for r in range(1, RANKS):
            same_files(tmp_path / "inputs", tmp_path / f"rank{r}")
            shutil.rmtree(tmp_path / f"rank{r}")
    if conftest.BACKEND != "cuda":
        same_files(d["one"], d["ranks"])


def test_child_mode_runs_on_one_rank(radmc3d, tmp_path):
    """radmc3d child (commands on stdin) stops under MPI with more ranks."""
    cmd = mpirun(radmc3d)
    d = prepare("run_simple_1", tmp_path / "m")
    r = run([*cmd, radmc3d, "child"], d, timeout=120, stdin=subprocess.DEVNULL)
    assert r.returncode != 0
    out = (d / "radmc3d.out").read_text()
    assert "child process runs on one MPI rank" in out


def test_farm_on_ranks(radmc3d, tmp_path):
    """mpirun -n 4 radmc3d farm: rank r runs the models r, r+4, ... alone;
    each model's files are those of its own run (test_farm)"""
    from test_farm import FARM, farm_lines, farm_models, same_model

    cmd = mpirun(radmc3d)
    d = tmp_path / "ranks"
    pristine, printed = farm_models(radmc3d, tmp_path)
    shutil.copytree(pristine, d)
    (d / "models.txt").write_text(farm_lines(radmc3d, FARM))
    out = run([*cmd, radmc3d, "farm", "models.txt"], d, check=True).stdout
    assert out.count(" done\n") == len(FARM), out
    assert "MPI ranks:" not in out
    for n in FARM:
        same_model(tmp_path / "own" / n, d / n, printed[n])
