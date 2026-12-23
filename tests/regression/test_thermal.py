"""radmc3d mctherm on the engine (cpu and cuda backends) against an
ensemble of Fortran runs with other seeds."""

import numpy as np
import pytest
from compare import agree, read_dust_temperature
from conftest import prepare, run

pytestmark = [pytest.mark.fortran, pytest.mark.stats]

# Calibrated with 4 engine seeds, compare.py's limits: run_simple_1 chi2
# <= 1.0, |bias| <= 0.04, temperatures * 1.03: bias >= 1.1; coupled
# run_simple_1_twodustspec chi2 <= 1.03, |bias| <= 0.02, * 1.03: >= 1.3;
# run_ppdisk_simple_1 (spherical) chi2 <= 1.14, |bias| <= 0.16, >= 4.4;
# run_simple_2_scatmat, tabulated scattering: chi2 <= 1.05, |bias| <= 0.04,
# >= 0.92
K, NPHOT = 8, 100_000


MODELS = [
    ("run_simple_1", {}),
    ("run_simple_1_twodustspec", {"itempdecoup": 0}),
    ("run_ppdisk_simple_1", {}),
    ("run_simple_2_scatmat", {"scattering_mode_max": 3}),
]


def mctherm(radmc3d, d, model, keys, backend, seed, threads):
    """Dust temperatures of one mctherm run of model in d."""
    d = d / f"{backend}{-seed}"
    prepare(model, d, nphot=NPHOT, iseed=seed, compute_backend=backend, **keys)
    r = run([radmc3d, "mctherm", "setthreads", str(threads)], d)
    if "built without CUDA" in r.stdout or "no CUDA-capable" in r.stdout:
        pytest.skip("radmc3d without CUDA or no GPU")
    assert r.returncode == 0, r.stdout[-3000:]
    assert backend == "fortran" or "runs in Fortran" not in r.stdout
    return read_dust_temperature(d / "dust_temperature.dat")


@pytest.mark.parametrize("model, keys", MODELS)
@pytest.mark.parametrize("backend", ["cpu", "cuda"])
def test_mctherm_engine_agrees_with_fortran(
    backend, model, keys, radmc3d, tmp_path
):
    """Seeds far apart: Fortran's threads use iseed + thread number."""
    x = mctherm(radmc3d, tmp_path, model, keys, backend, -7, 4)
    runs = [
        mctherm(radmc3d, tmp_path, model, keys, "fortran", -1000 * (s + 1), 1)
        for s in range(K)
    ]
    ok, chi2, bias = agree(x, np.array(runs))
    assert ok, f"chi2 = {chi2:.3f}, bias = {bias:+.3f}"
