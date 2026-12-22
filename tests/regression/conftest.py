import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def pytest_addoption(parser):
    parser.addoption(
        "--radmc3d",
        default=os.environ.get("RADMC3D", ROOT / "build" / "radmc3d"),
        help="radmc3d executable to test (default: $RADMC3D or build/radmc3d)",
    )


def pytest_configure(config):
    markers = (
        "fortran mctherm image sed lines scattering polarization "
        "multispecies spherical amr layers thermbc userdef"
    )
    for m in markers.split():
        config.addinivalue_line("markers", m)


@pytest.fixture(scope="session")
def radmc3d(request):
    exe = Path(request.config.getoption("--radmc3d")).resolve()
    if not exe.is_file():
        pytest.exit(f"radmc3d not found: {exe} (build it or pass --radmc3d)")
    return exe
