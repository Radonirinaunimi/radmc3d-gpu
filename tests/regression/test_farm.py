"""radmc3d farm: a list of models in one process, each as its own run."""

import filecmp
import os
import shutil

import pytest
from conftest import BACKEND, openmp, prepare, run
from test_lines import nlte_model

# name: model, radmc3d.inp keys, commands. Gas temperatures from a file,
# then from the dust (tgas_eq_tdust), regular and spherical grids, an
# oct-tree-free LVG model: what one model leaves must not reach the next
FARM = {
    "dust": ("run_simple_1", {}, "mctherm image lambda 10 npix 16"),
    "lte": (
        "run_lines_lte_3d_1",
        {},
        "image iline 2 widthkms 3 linenlam 6 npix 16",
    ),
    "tdust": (
        "run_lines_lte_3d_2",
        {"tgas_eq_tdust": 1},
        "image iline 1 widthkms 3 linenlam 6 npix 16",
    ),
    "disc": (
        "run_ppdisk_simple_1_line",
        {},
        "image iline 2 widthkms 6 linenlam 6 incl 50 npix 16",
    ),
    "nlte": (None, {}, "calcpop writepop image iline 2 linenlam 4 npix 8"),
    # no compute_backend: Fortran after the engine's models
    "plain": (
        "run_lines_lte_3d_1",
        {"compute_backend": None},
        "image iline 1 widthkms 3 linenlam 4 npix 8",
    ),
}
if BACKEND == "cuda":  # its thermal MC depends on the photons' order
    del FARM["dust"]
OWN = {"radmc3d.out", "radmc3d_farm.done"}


def printed(text):
    return [x for x in text.splitlines() if "Elapsed time" not in x]


def same_model(a, b, out):
    """a and b hold the same files, byte for byte, but the farm's own, and
    b's radmc3d.out is out, what a's run printed"""
    f = sorted(set(os.listdir(a)) - OWN)
    assert f == sorted(set(os.listdir(b)) - OWN), (a, b)
    assert filecmp.cmpfiles(a, b, f, shallow=False)[0] == f, (a, b)
    assert printed((b / "radmc3d.out").read_text()) == printed(out), b


def farm_lines(radmc3d, names):
    """models.txt's lines for the models names (one thread each)"""
    one = " setthreads 1" if openmp(str(radmc3d)) else ""
    return "\n".join(f"{n} {FARM[n][2]}{one}" for n in names) + "\n"


def farm_models(radmc3d, d):
    """The models of FARM in d/own, each run by itself; their inputs (in
    d/pristine) and what each printed"""
    keys = {"nphot": 10_000, "tally_mode": "fixed"}
    for name, (model, inp, cmd) in FARM.items():
        m = d / "own" / name
        if model:
            prepare(model, m, **keys, **{k: v for k, v in inp.items() if v})
            if "compute_backend" in inp:
                f = m / "radmc3d.inp"
                t = f.read_text().splitlines()
                t = [x for x in t if not x.startswith("compute_backend")]
                f.write_text("\n".join(t) + "\n")
            if "mctherm" not in cmd:  # dust temperatures (and tgas_eq_tdust)
                h = (m / "dust_density.inp").read_text().split()[:3]
                n = int(h[1]) * int(h[2])
                t = "\n".join(f"{20 + i % 37}" for i in range(n))
                (m / "dust_temperature.dat").write_text(
                    f"1\n{h[1]}\n{h[2]}\n{t}\n"
                )
        else:
            nlte_model(m, "cart", lines_mode=3, **keys)
            shutil.rmtree(d / "own" / f"{name}_src")
    pristine = d / "pristine"
    shutil.copytree(d / "own", pristine)
    out = {}
    for name, (_, _, cmd) in FARM.items():
        m = d / "own" / name
        r = run([radmc3d, *cmd.split(), "setthreads", "1"], m)
        assert r.returncode == 0 and "ERROR" not in r.stdout, r.stdout[-3000:]
        out[name] = r.stdout
    return pristine, out


def test_farm(radmc3d, tmp_path):
    """Each model of a farm writes what it writes when run by itself: the
    list forwards, backwards and split over two workers (k of n); a
    finished model is skipped when the farm runs again."""
    pristine, out = farm_models(radmc3d, tmp_path)
    names = list(FARM)
    for case, order, workers in (
        ("forwards", names, 1),
        ("backwards", names[::-1], 1),
        ("split", names, 2),
    ):
        d = tmp_path / case
        shutil.copytree(pristine, d)
        lines = farm_lines(radmc3d, order)
        (d / "models.txt").write_text("# a farm\n\n" + lines)
        for k in range(workers):
            w = [] if workers == 1 else [str(k), str(workers)]
            r = run([radmc3d, "farm", "models.txt", *w], d)
            assert r.returncode == 0, r.stdout[-3000:]
            mine = order[k::workers]
            assert r.stdout.count(" started") == len(mine), r.stdout
            assert r.stdout.count(" done\n") == len(mine), r.stdout
        for n in names:
            same_model(tmp_path / "own" / n, d / n, out[n])
    r = run([radmc3d, "farm", "models.txt"], d)
    assert r.stdout.count("done before, skipped") == len(names), r.stdout
    assert r.returncode == 0


def test_farm_stops_with_a_model(radmc3d, tmp_path):
    """A model that stops radmc3d ends the farm: the models before it are
    marked done, it and the ones after it are not; a missing directory
    stops it too"""
    d = tmp_path / "farm"
    for n in ("a", "c"):
        prepare("run_lines_lte_3d_1", d / n)
    shutil.copytree(d / "a", d / "b")
    (d / "b" / "lines.inp").write_text("2\n1\nxx leiden 0 0 0\n")  # no data
    cmd = "image iline 2 widthkms 3 linenlam 4 npix 8"
    (d / "models.txt").write_text("\n".join(f"{n} {cmd}" for n in "abc"))
    run([radmc3d, "farm", "models.txt"], d)
    done = [(d / n / "radmc3d_farm.done").exists() for n in "abc"]
    assert done == [True, False, False]
    (d / "models.txt").write_text(f"nowhere {cmd}\n")
    r = run([radmc3d, "farm", "models.txt"], d)
    assert "no directory nowhere" in r.stdout


@pytest.mark.parametrize("workers", ["1 1", "-1 2", "3 2"])
def test_farm_worker_out_of_range(workers, radmc3d, tmp_path):
    """farm <file> k n wants 0 <= k < n"""
    (tmp_path / "models.txt").write_text("")
    r = run([radmc3d, "farm", "models.txt", *workers.split()], tmp_path)
    assert r.returncode != 0 or "ERROR" in r.stdout
