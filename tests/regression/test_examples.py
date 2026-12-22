"""Run radmc3d on copies of the examples/ models, with fewer photons."""

import pytest
from conftest import prepare, run, userdef_build

NPHOT = 10_000
OUTPUT = {
    "mctherm": "dust_temperature.dat",
    "image": "image.out",
    "sed": "spectrum.out",
}

# model: (radmc3d commands, feature markers)
MODELS = {
    "run_simple_1": (
        ["mctherm", "image lambda 1000 incl 60 phi 30", "sed incl 60 phi 30"],
        "mctherm image sed",
    ),
    "run_simple_1_twodustspec": (["mctherm"], "mctherm multispecies"),
    "run_simple_2_scatiso": (
        ["mctherm", "image lambda 10 incl 60"],
        "mctherm image scattering",
    ),
    "run_simple_2_scatmat": (
        ["mctherm", "image lambda 10 incl 60"],
        "mctherm image scattering polarization",
    ),
    "run_spher1d_1": (["mctherm", "sed"], "mctherm sed spherical"),
    "run_spher2d_1": (
        ["mctherm", "image lambda 10 incl 60"],
        "mctherm image spherical",
    ),
    "run_spher2d_1_nomirror": (["mctherm"], "mctherm spherical"),
    "run_simple_1_userdef_refined": (["mctherm"], "mctherm amr userdef"),
    "run_simple_1_layers": (["mctherm"], "mctherm layers"),
    "run_simple_1_thermbc": (["mctherm"], "mctherm thermbc"),
    "run_ppdisk_simple_1": (
        ["mctherm", "image lambda 1000 incl 60"],
        "mctherm image spherical scattering",
    ),
    "run_lines_lte_3d_1": (["image iline 1 incl 60 phi 30"], "image lines"),
    "run_simple_1_align": (
        ["mctherm", "image lambda 400 incl 45 phi 45 stokes"],
        "mctherm image polarization",
    ),
}
# Known upstream bugs, model: reason
XFAIL = {
    "run_simple_1_align": "image: STOP 8202 in "
    "find_dust_alignfact_interpol (dust_module.f90) at -O2"
}


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model,cmds",
    [
        pytest.param(
            m,
            c,
            id=m,
            marks=[getattr(pytest.mark, f) for f in f.split()]
            + ([pytest.mark.xfail(reason=XFAIL[m])] if m in XFAIL else []),
        )
        for m, (c, f) in MODELS.items()
    ],
)
def test_example(model, cmds, radmc3d, tmp_path, request):
    d = prepare(model, tmp_path / model, nphot=NPHOT, nphot_scat=NPHOT)
    if (d / "userdef_module.f90").exists():
        radmc3d = userdef_build(d / "userdef_module.f90", tmp_path / "build")

    for cmd in cmds:
        r = run([radmc3d, *cmd.split()], d)
        # radmc3d exits with 0 after an ERROR (only a STOP gives a nonzero
        # status), so check its output too
        ok = r.returncode == 0 and "ERROR" not in r.stdout + r.stderr
        assert ok and (d / OUTPUT[cmd.split()[0]]).is_file(), (
            f"{cmd}:\n{r.stdout[-3000:]}{r.stderr[-3000:]}"
        )
        backend = request.config.getoption("--backend")
        assert backend == "fortran" or f"Compute backend: {backend}" in r.stdout
