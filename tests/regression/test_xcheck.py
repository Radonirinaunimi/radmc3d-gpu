import pytest
from conftest import prepare, run

# Models with a regular grid, Cartesian and spherical (1-D to 3-D)
MODELS = [
    "run_simple_1",
    "run_spher1d_1",
    "run_spher2d_1",
    "run_spher2d_1_nomirror",
    "run_ppdisk_simple_1",
    "run_simple_1_thermbc",
]


@pytest.mark.fortran
@pytest.mark.parametrize("model", MODELS)
def test_grid(model, radmc3d, tmp_path):
    """The engine's grid == Fortran's: cell volumes and point location."""
    exe = radmc3d.parent / "xcheck_grid"
    if not exe.is_file():
        pytest.skip("xcheck_grid not built (configure with -DBUILD_TESTING=ON)")
    d = prepare(model, tmp_path / model)
    r = run([exe], d)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert "volume mismatches:            0" in r.stdout, r.stdout[-2000:]
