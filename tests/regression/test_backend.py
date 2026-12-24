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
    """Where the engine can't do the model yet (here ifast), Fortran runs
    it, with the same result."""
    _, f = mctherm(radmc3d, tmp_path, "fortran", ifast=1)
    out, c = mctherm(radmc3d, tmp_path, "cpu", ifast=1)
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


@pytest.mark.parametrize("cmd", ["mctherm", "mcmono"])
def test_quantum_grains_stop_as_in_fortran(cmd, radmc3d, tmp_path):
    """Quantum heating is not functional in Fortran (quantum_init is never
    called): with incl_quantum the engine hands over, and Fortran stops
    with the same error as on its own."""
    from test_mono import mono_inputs

    err = []
    for backend in ("fortran", "cpu"):
        d = prepare(
            "run_simple_1",
            tmp_path / backend,
            nphot=1000,
            compute_backend=backend,
            incl_quantum=-2,
        )
        mono_inputs(d, nphot=1000)
        out = run([radmc3d, cmd], d).stdout
        assert (backend == "cpu") == ("the Monte Carlo runs in Fortran" in out)
        err += [[x for x in out.splitlines() if "ERROR" in x]]
    assert err[0] and err[0] == err[1], err


def test_local_observer_with_scattering_stops_as_in_fortran(radmc3d, tmp_path):
    """A movie with a local observer (movie.inp format -1) and scattering:
    the camera stops before any Monte Carlo, on every backend alike."""
    from test_mono import mono_inputs

    au, err = 1.496e13, []
    for backend in ("fortran", "cpu"):
        d = prepare(
            "run_simple_2_scatiso",
            tmp_path / backend,
            nphot_scat=1000,
            compute_backend=backend,
        )
        mono_inputs(d)
        (d / "movie.inp").write_text(
            f"-1\n1\n0 0 0 0.4 0.4 0 {3 * au} {-2 * au} {25 * au}\n"
        )
        a = "movie lambda 0.5 npix 8 nofluxcons".split()
        out = run([radmc3d, *a], d).stdout
        assert not list(d.glob("image*.out"))
        err += [[x for x in out.splitlines() if "ERROR" in x]]
    assert err[0] and err[0] == err[1], err
    assert "scattering not yet implemented with local observer" in err[0][0]
