import pytest
from conftest import prepare, run

pytestmark = pytest.mark.fortran


def mctherm(radmc3d, d, backend, **keys):
    """Runs mctherm in d/backend; returns (stdout, that directory)."""
    d = d / backend
    prepare(
        "run_simple_1",
        d,
        nphot=10_000,
        iseed=-5,
        compute_backend=backend,
        **keys,
    )
    return run([radmc3d, "mctherm"], d).stdout, d


def test_cpu_backend_falls_back_unchanged(radmc3d, tmp_path):
    """Where the engine can't do the model yet (here the modified random
    walk), Fortran runs it, with the same result."""
    _, f = mctherm(radmc3d, tmp_path, "fortran", modified_random_walk=1)
    out, c = mctherm(radmc3d, tmp_path, "cpu", modified_random_walk=1)
    assert "Compute backend: cpu" in out
    assert "the Monte Carlo runs in Fortran" in out
    t = [(d / "dust_temperature.dat").read_bytes() for d in (f, c)]
    assert t[0] == t[1]


def test_cuda_backend_starts_or_explains(radmc3d, tmp_path):
    out, d = mctherm(radmc3d, tmp_path, "cuda")
    if "built without CUDA" in out:
        assert "ERROR" in out
        assert not (d / "dust_temperature.dat").exists()
    else:
        assert "Compute backend: cuda, device" in out, out[-2000:]


def test_unknown_backend_is_an_error(radmc3d, tmp_path):
    out, d = mctherm(radmc3d, tmp_path, "gpu")
    assert "ERROR" in out and "not gpu" in out
    assert not (d / "dust_temperature.dat").exists()
