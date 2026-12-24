import pytest
from conftest import openmp, prepare, run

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


def test_ifast_on_the_engine(radmc3d, tmp_path):
    """ifast (Fortran's approximate temperature cache) runs on the engine
    as the exact update, with a note: the temperatures of ifast 0."""
    t = []
    for ifast in (0, 1):
        d = prepare(
            "run_simple_1",
            tmp_path / str(ifast),
            nphot=10_000,
            compute_backend="cpu",
            ifast=ifast,
        )
        out = run([radmc3d, "mctherm", "setthreads", "1"], d).stdout
        assert "Compute backend: cpu" in out
        assert "runs in Fortran" not in out
        assert ("ifast ignored" in out) == (ifast == 1)
        t += [(d / "dust_temperature.dat").read_bytes()]
    assert t[0] == t[1]


@pytest.mark.parametrize("case", ["cylindrical", "irestart"])
def test_hands_over_where_fortran_stops(case, radmc3d, tmp_path):
    """The engine hands over only where Fortran stops (also quantum grains
    and spherical self-checks, below): cylindrical grids and restarts from
    a safety backup; the run stops alike."""
    err = []
    for backend in ("fortran", "cpu"):
        keys = {"irestart": 1} if case == "irestart" else {}
        d = prepare(
            "run_simple_1",
            tmp_path / backend,
            nphot=1000,
            compute_backend=backend,
            **keys,
        )
        if case == "cylindrical":
            g = (d / "amr_grid.inp").read_text().splitlines()
            g[2] = "200"
            (d / "amr_grid.inp").write_text("\n".join(g) + "\n")
        r = run([radmc3d, "mctherm"], d)
        out = r.stdout + (r.stderr or "")
        err += [[x for x in out.splitlines() if "ERR" in x or "STOP" in x]]
    assert err[0] and err[0] == err[1], err


MC_OPTIONS = (
    [
        ("mctherm", "run_simple_2_scatiso", keys)
        for keys in [
            {"scattering_mode_max": 0},
            {"scattering_mode_max": 1},
            {"scattering_mode_max": 2},
            {"itempdecoup": 0},
            {"ifast": 2, "enthres": 0.1},
            {"iranfreqmode": 1},
            {"mc_weighted_photons": 0},
            {"modified_random_walk": 1, "mrw_count_trigger": 5},
            {"optimized_motion": 1, "optim_dtau": 3},
            {"debug_write_stats": 1, "countwrite": 500},
            {"mc_safetymode": 1},
            {"ntemp": 500, "temp0": 1, "temp1": 1e5},
        ]
    ]
    + [
        ("mctherm", "run_simple_2_scatmat", {"scattering_mode_max": m})
        for m in (3, 4, 5)
    ]
    + [
        ("mcmono", "run_simple_2_scatiso", {"scattering_mode_max": 2}),
        ("mcmono", "run_simple_2_scatiso", {"mc_scat_maxtauabs": 5}),
        ("mcmono", "run_simple_2_scatmat", {"scattering_mode_max": 5}),
    ]
)


@pytest.mark.parametrize("cmd, model, keys", MC_OPTIONS)
def test_mc_options_on_the_engine(cmd, model, keys, radmc3d, tmp_path):
    """The Monte Carlo options of radmc3d.inp all run on the engine, with no
    hand-over (other sources, grids and the camera have their own tests)."""
    from test_mono import mono_inputs

    d = prepare(
        model, tmp_path / "m", nphot=2000, compute_backend="cpu", **keys
    )
    if cmd == "mcmono":
        mono_inputs(d, nphot=2000)
    r = run([radmc3d, cmd], d)
    assert r.returncode == 0 and "ERROR" not in r.stdout, r.stdout[-3000:]
    assert "Compute backend: cpu" in r.stdout
    assert "runs in Fortran" not in r.stdout, r.stdout[-3000:]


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


def test_diagnostics_on_the_engine(radmc3d, tmp_path):
    """debug_write_stats: mctherm writes statistics.out and
    photon_statistics.out as Fortran does (the counts as Fortran's, to
    the noise), mcmono statistics.out; progress every countwrite photons."""
    from test_mono import mono_inputs

    out, files = {}, {}
    for backend in ("fortran", "cpu"):
        d = prepare(
            "run_simple_1",
            tmp_path / backend,
            nphot=20_000,
            compute_backend=backend,
            debug_write_stats=1,
            countwrite=5000,
        )
        r = run([radmc3d, "mctherm", "setthreads", "1"], d, check=True)
        out[backend] = r.stdout
        t = (d / "photon_statistics.out").read_text().split()
        files[backend] = (d / "statistics.out").read_text(), t[:2], len(t)
        files[backend] += (sum(map(float, t[2:])),)
        mono_inputs(d)
        (d / "statistics.out").unlink()
        run([radmc3d, "mcmono", "setthreads", "1"], d, check=True)
        files[backend] += ((d / "statistics.out").read_text(),)
    assert "runs in Fortran" not in out["cpu"]
    f, c = files["fortran"], files["cpu"]
    assert f[:3] == c[:3] and f[4] == c[4], (f, c)
    assert abs(c[3] / f[3] - 1) < 0.02, (f[3], c[3])
    for backend, s in out.items():
        n = [int(x.split()[-1]) for x in s.splitlines() if "Photon nr" in x]
        # serial Fortran shows the photon index, one behind its counter
        k = backend == "fortran" and not openmp(str(radmc3d))
        assert n == [i - k for i in (5000, 10000, 15000, 20000)], n


@pytest.mark.parametrize("model", ["run_simple_1", "run_spher2d_1"])
def test_safety_mode(model, radmc3d, tmp_path):
    """mc_safetymode (Fortran's self-checks): on Cartesian grids the engine
    runs; on spherical ones Fortran stops on its checks, so the engine
    hands over and the run stops alike."""
    err = []
    for backend in ("fortran", "cpu"):
        d = prepare(
            model,
            tmp_path / backend,
            nphot=2000,
            compute_backend=backend,
            mc_safetymode=1,
        )
        r = run([radmc3d, "mctherm", "setthreads", "1"], d)
        assert "SAFE MODE" in r.stdout
        fell_back = "the Monte Carlo runs in Fortran" in r.stdout
        assert fell_back == (backend == "cpu" and model == "run_spher2d_1")
        err += [[x for x in r.stdout.splitlines() if "ERROR" in x]]
    assert err[0] == err[1], err
    assert bool(err[0]) == (model == "run_spher2d_1"), err
