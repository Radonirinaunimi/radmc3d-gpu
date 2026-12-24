"""radmc3d mcmono, and images with the scattering source, on the engine
(compute_backend = cpu, cuda) against an ensemble of Fortran runs with
other seeds."""

import os
import shutil

import numpy as np
import pytest
from compare import agree, read_mean_intensity
from conftest import ROOT, prepare, run

pytestmark = [pytest.mark.fortran, pytest.mark.stats, pytest.mark.scattering]

K = 8
# Calibrated with K = 8 and 8 engine seeds, on sums over blocks of 4^3
# cells (single cells are too sparse): same code chi2 <= 1.16, |bias| <=
# 0.17; meanint * 1.03: |bias| >= 0.34. With Henyey-Greenstein: chi2 <=
# 1.11, |bias| <= 0.11; * 1.03: >= 0.38. With all sources: chi2 <= 1.09,
# |bias| <= 0.13; * 1.05: >= 0.36 (* 1.03: 0.18-0.44, not always caught).
CHI2_MAX, BIAS_MAX = 1.5, 0.3


def mono_inputs(d, nphot=3000, cold=False, **keys):
    """Inputs of radmc3d mcmono for the model in d: a dust temperature
    (10-310 K over the cells; cold: 0 K, no thermal emission), three
    wavelengths, nphot_mono and keys."""
    t = (d / "dust_density.inp").read_text().split()
    ncells, nspec = int(t[1]), int(t[2])
    temp = [
        0 if cold else 10 + 300 * (i * 7919 % ncells) / ncells
        for i in range(ncells)
    ]
    (d / "dust_temperature.dat").write_text(
        "\n".join(map(str, [1, ncells, nspec, *temp * nspec])) + "\n"
    )
    (d / "mcmono_wavelength_micron.inp").write_text("3\n0.5\n2.0\n10.0\n")
    with open(d / "radmc3d.inp", "a") as f:
        for k, v in {"nphot_mono": nphot, **keys}.items():
            f.write(f"{k} = {v}\n")
    return d


def mcmono_run(radmc3d, d, threads):
    """radmc3d mcmono in d; skips the test if CUDA is wanted but absent."""
    r = run([radmc3d, "mcmono", "setthreads", str(threads)], d)
    if "built without CUDA" in r.stdout or "no CUDA-capable" in r.stdout:
        pytest.skip("radmc3d without CUDA or no GPU")
    assert r.returncode == 0, r.stdout[-3000:]
    return r.stdout


def mcmono(radmc3d, d, backend, seed, mode=1, sources=False):
    """Mean intensity of one mcmono run in d/<backend><seed>, summed over
    blocks of 4^3 cells; with sources all kinds (add_sources), no star
    spheres (Fortran stops on them in Cartesian grids)."""
    from test_xcheck import add_sources

    d = d / f"{backend}{-seed}_{mode}{'s' * sources}"
    prepare(
        "run_simple_2_scatiso",
        d,
        iseed=seed,
        compute_backend=backend,
        scattering_mode_max=mode,
    )
    if sources:
        add_sources(d, thermbc=True, spheres=False)
    mono_inputs(d, nphot=20_000)
    out = mcmono_run(radmc3d, d, 4)
    assert backend == "fortran" or "runs in Fortran" not in out, out[-2000:]
    n = [int(i) for i in (d / "amr_grid.inp").read_text().split()[7:10]]
    j = read_mean_intensity(d / "mean_intensity.out").reshape(*n[::-1], -1)
    b = [k // 4 for k in n[::-1]]
    return j.reshape(b[0], 4, b[1], 4, b[2], 4, -1).sum((1, 3, 5)).ravel()


@pytest.mark.parametrize("mode, sources", [(1, False), (2, False), (1, True)])
@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_mcmono_engine_agrees_with_fortran(
    backend, mode, sources, radmc3d, tmp_path
):
    """Seeds far apart: Fortran's threads use iseed + thread number. Mode:
    scattering_mode_max (2: Henyey-Greenstein); sources: all kinds."""
    x = mcmono(radmc3d, tmp_path, backend, -7, mode, sources)
    runs = [
        mcmono(radmc3d, tmp_path, "fortran", -1000 * (s + 1), mode, sources)
        for s in range(K)
    ]
    ok, chi2, bias = agree(x, np.array(runs), CHI2_MAX, BIAS_MAX)
    assert ok, (chi2, bias)


def image(radmc3d, d, backend, seed, mode, disc=False):
    """A 32^2 image at 0.5 micron with the scattering source of one run in
    d/<backend><seed>, summed over blocks of 4^2 pixels; scattering_mode
    mode (4, 5: run_simple_2_scatmat, all Stokes components); disc: of the
    2-D axisymmetric run_spher2d_1_nomirror with run_simple_2_scatmat's dust
    (the camera's dust_2daniso, mode 5)."""
    d = d / f"img{backend}{-seed}_{mode}{'disc' if disc else ''}"
    keys = dict(iseed=seed, compute_backend=backend, scattering_mode_max=mode)
    if disc:
        prepare(
            "run_spher2d_1_nomirror",
            d,
            nphot_scat=100_000,
            dust_2daniso_nphi=12,
            **keys,
        )
        src = ROOT / "examples" / "run_simple_2_scatmat"
        shutil.copy(src / "dustkapscatmat_silicate.inp", d)
        (d / "dustopac.inp").write_text("2\n1\n===\n10\n0\nsilicate\n---\n")
    else:
        model = "run_simple_2_scatmat" if mode >= 4 else "run_simple_2_scatiso"
        prepare(model, d, nphot_scat=200_000, **keys)
    mono_inputs(d)
    a = "image lambda 0.5 incl 50 phi 30 npix 32 setthreads 4".split()
    a += ["stokes"] if mode >= 4 else []
    r = run([radmc3d, *a], d)
    if "built without CUDA" in r.stdout or "no CUDA-capable" in r.stdout:
        pytest.skip("radmc3d without CUDA or no GPU")
    assert r.returncode == 0, r.stdout[-3000:]
    assert backend == "fortran" or "runs in Fortran" not in r.stdout
    v = np.array((d / "image.out").read_text().split()[7:], float)
    v = v.reshape(8, 4, 8, 4, -1).sum((1, 3))
    return np.moveaxis(v, -1, 0).ravel()


@pytest.mark.parametrize("mode", [1, 2, 4, 5])
@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_image_engine_agrees_with_fortran(backend, mode, radmc3d, tmp_path):
    """The Fortran camera on the engine's scattering source (modes 4, 5:
    I, Q, U, V). Calibrated (8 seeds): same code chi2 <= 1.23, |bias| <=
    0.57 (the blocks share the scattering source, so the bias scatters
    widely); image * 1.03: bias 0.67-1.45; modes 4, 5: chi2 <= 1.54, |bias|
    <= 0.18, * 1.03: bias 0.17-0.44. So the standard limits: wiring errors,
    not 3%."""
    x = image(radmc3d, tmp_path, backend, -7, mode)
    runs = [
        image(radmc3d, tmp_path, "fortran", -1000 * (s + 1), mode)
        for s in range(K)
    ]
    ok, chi2, bias = agree(x, np.array(runs))
    assert ok, (chi2, bias)


@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_2d_axisymmetric_scattering(backend, radmc3d, tmp_path):
    """As test_image_engine_agrees_with_fortran, for a 2-D axisymmetric model
    (the camera's dust_2daniso: a scattering source for 13 azimuths).
    Calibrated (8 seeds): chi2 <= 1.23, |bias| <= 0.18; same code chi2 <=
    1.15, |bias| <= 0.17; image * 1.03: chi2 >= 33."""
    x = image(radmc3d, tmp_path, backend, -7, 5, disc=True)
    runs = [
        image(radmc3d, tmp_path, "fortran", -1000 * (s + 1), 5, disc=True)
        for s in range(K)
    ]
    ok, chi2, bias = agree(x, np.array(runs))
    assert ok, (chi2, bias)


def test_fixed_tallies_do_not_depend_on_threads(radmc3d, tmp_path):
    """tally_mode = fixed: the same file on 1 thread and on all of them
    (radmc3d allows at most the number of processors), close to
    tally_mode = float."""
    out = {}
    for mode, threads in [
        ("fixed", 1),
        ("fixed", os.cpu_count()),
        ("float", 1),
    ]:
        d = tmp_path / f"{mode}{threads}"
        prepare(
            "run_simple_2_scatiso",
            d,
            compute_backend="cpu",
            scattering_mode_max=1,
            tally_mode=mode,
        )
        mono_inputs(d, nphot=20_000)
        run([radmc3d, "mcmono", "setthreads", str(threads)], d, check=True)
        out[mode, threads] = (d / "mean_intensity.out").read_bytes()
    assert out["fixed", 1] == out["fixed", os.cpu_count()]
    a, b = [np.array(out[k].split()[6:], float) for k in out if k[1] == 1]
    # Rounding is up to half a unit per segment: faint cells differ more
    assert np.allclose(a, b, rtol=1e-6, atol=1e-5 * b.max())
    assert abs(a.sum() / b.sum() - 1) < 1e-10


def test_fixed_tallies_on_cuda_equal_the_cpu(radmc3d, tmp_path):
    """tally_mode = fixed: the same file from two GPU runs (float atomics
    add up in another order every time) and from the cpu backend."""
    out = []
    for k, backend in enumerate(["cuda", "cuda", "cpu"]):
        d = tmp_path / f"{backend}{k}"
        prepare(
            "run_simple_2_scatiso",
            d,
            compute_backend=backend,
            scattering_mode_max=1,
            tally_mode="fixed",
        )
        mono_inputs(d, nphot=20_000)
        mcmono_run(radmc3d, d, 8)
        out.append((d / "mean_intensity.out").read_bytes())
    assert out[0] == out[1] == out[2]


def test_selectscat_and_maxnrscat_on_the_engine(radmc3d, tmp_path):
    """The command-line options on the engine (fixed tallies, every photon
    its own random numbers): selectscat 1 1 plus selectscat 2 1000000000
    is the whole mean intensity, and maxnrscat 1 ends each photon at its
    first scattering, which is selectscat 1 1."""
    j = {}
    for opt in ["", "selectscat 1 1", "selectscat 2 1000000000", "maxnrscat 1"]:
        d = prepare(
            "run_simple_2_scatiso",
            tmp_path / ("run_" + opt.replace(" ", "_")),
            compute_backend="cpu",
            scattering_mode_max=1,
            tally_mode="fixed",
        )
        mono_inputs(d, nphot=20_000)
        out = run([radmc3d, "mcmono", *opt.split()], d, check=True).stdout
        assert "runs in Fortran" not in out, out[-2000:]
        assert ("ANALYSIS MODE" in out) == opt.startswith("selectscat")
        j[opt] = read_mean_intensity(d / "mean_intensity.out")
    first, rest = j["selectscat 1 1"], j["selectscat 2 1000000000"]
    assert 0 < first.sum() < j[""].sum() and rest.sum() > 0
    assert np.allclose(first + rest, j[""], rtol=1e-12, atol=0)
    assert np.array_equal(j["maxnrscat 1"], first)


def test_simplescat_stays_in_fortran(radmc3d, tmp_path):
    """simplescat (deterministic single scattering, spherical grids, one
    central star) is not ported: the image is Fortran's on any backend."""
    img = []
    for backend in ("fortran", "cpu"):
        d = prepare(
            "run_spher2d_1",
            tmp_path / backend,
            compute_backend=backend,
            scattering_mode_max=1,
        )
        mono_inputs(d)
        args = "image lambda 1.0 incl 30 npix 40 simplescat".split()
        run([radmc3d, *args], d, check=True)
        img += [(d / "image.out").read_bytes()]
    assert img[0] == img[1]
