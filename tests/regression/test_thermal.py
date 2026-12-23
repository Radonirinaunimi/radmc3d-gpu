"""radmc3d mctherm on the engine (compute_backend = cpu) against an
ensemble of Fortran runs with other seeds."""

import numpy as np
import pytest
from compare import agree, read_dust_temperature
from conftest import prepare, run

pytestmark = [pytest.mark.fortran, pytest.mark.stats]

# Calibrated on run_simple_1 with 4 engine seeds: chi2 <= 1.0, |bias| <=
# 0.04; temperatures * 1.03: bias >= 1.1 (compare.py's limits)
K, NPHOT = 8, 100_000


def mctherm(radmc3d, d, backend, seed, threads):
    """Dust temperatures of one mctherm run of run_simple_1 in d."""
    d = d / f"{backend}{-seed}"
    prepare("run_simple_1", d, nphot=NPHOT, iseed=seed, compute_backend=backend)
    r = run([radmc3d, "mctherm", "setthreads", str(threads)], d, check=True)
    assert backend == "fortran" or "runs in Fortran" not in r.stdout
    return read_dust_temperature(d / "dust_temperature.dat")


def test_mctherm_cpu_agrees_with_fortran(radmc3d, tmp_path):
    """Seeds far apart: Fortran's threads use iseed + thread number."""
    runs = [
        mctherm(radmc3d, tmp_path, "fortran", -1000 * (s + 1), 1)
        for s in range(K)
    ]
    x = mctherm(radmc3d, tmp_path, "cpu", -7, 4)
    ok, chi2, bias = agree(x, np.array(runs))
    assert ok, f"chi2 = {chi2:.3f}, bias = {bias:+.3f}"
