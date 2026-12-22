"""The comparator accepts radmc3d against itself and catches a 3% shift."""

import numpy as np
import pytest
from compare import agree, read_dust_temperature
from conftest import prepare, run

K, NPHOT = 8, 100_000


@pytest.fixture(scope="module", params=["run_simple_1", "run_ppdisk_simple_1"])
def temperatures(request, radmc3d, tmp_path_factory):
    """Dust temperatures of K + 1 mctherm runs, one seed each."""
    tmp = tmp_path_factory.mktemp(request.param)
    runs = []
    for seed in range(1, K + 2):
        d = prepare(request.param, tmp / f"{seed}", nphot=NPHOT, iseed=-seed)
        run([radmc3d, "mctherm"], d, check=True)
        runs.append(read_dust_temperature(d / "dust_temperature.dat"))
    return np.array(runs)


@pytest.mark.fortran
@pytest.mark.stats
def test_same_code_agrees(temperatures):
    ok, chi2, bias = agree(temperatures[-1], temperatures[:-1])
    assert ok, f"chi2 = {chi2:.3f}, bias = {bias:+.3f}"


@pytest.mark.fortran
@pytest.mark.stats
def test_three_percent_shift_fails(temperatures):
    ok, chi2, bias = agree(1.03 * temperatures[-1], temperatures[:-1])
    assert not ok, f"chi2 = {chi2:.3f}, bias = {bias:+.3f}"
