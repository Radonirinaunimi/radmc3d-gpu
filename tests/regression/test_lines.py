"""Level populations on the engine == Fortran's (calcpop writepop)."""

import conftest
import numpy as np
import pytest
from conftest import BACKEND, prepare, run, userdef_build
from test_image import compare
from test_xcheck import OCTREES, SPHER, linelist, write_grid, write_octree


def gas_temperature(d, f):
    """gas_temperature.inp with f(i, t) for cell i (t: the old value, or
    20 K + 0.01 i if there is none)"""
    p = d / "gas_temperature.inp"
    n = int((d / "numberdens_co.inp").read_text().split()[1])
    old = (
        p.read_text().split()[2:]
        if p.exists()
        else [20 + 0.01 * i for i in range(n)]
    )
    t = "\n".join(f"{f(i, float(v)):.9g}" for i, v in enumerate(old))
    p.write_text(f"1\n{n}\n{t}\n")


def shifted_levels(d, shift=7.5):
    """CO with its levels shifted up by shift cm^-1 (the ground state not
    at 0), and of its levels only 1, 2, 4 and 5 stored (lines 2-1, 5-4)"""
    t = (d / "molecule_co.inp").read_text().split("\n")
    i = next(
        k for k, x in enumerate(t) if x.upper().startswith("!NUMBER OF ENERGY")
    )
    for k in range(i + 3, i + 3 + int(t[i + 1])):
        v = t[k].split()
        t[k] = f"{v[0]} {float(v[1]) + shift!r} {' '.join(v[2:])}"
    (d / "molecule_co.inp").write_text("\n".join(t))
    (d / "lines.inp").write_text("2\n1\nco leiden 1 4 0\n1 2 4 5\n")


# The disc has no gas or dust temperature before mctherm. "cold": some cells
# below the partition table (its first value and Fortran's warning);
# "hot": one beyond it (Fortran stops).
CASES = {
    "3d": ("run_lines_lte_3d_1", None),
    "disc": ("run_ppdisk_simple_1_line", lambda i, t: t),
    "linelist": ("run_lines_lte_3d_1", None),
    "subset": ("run_lines_lte_3d_1", None),
    "cold": ("run_lines_lte_3d_1", lambda i, t: 2.0 if i % 7 == 0 else t),
    "hot": ("run_lines_lte_3d_1", lambda i, t: 2e5 if i == 1000 else t),
}


@pytest.mark.parametrize("case", CASES)
def test_ltepop(case, radmc3d, tmp_path):
    """LTE populations (lines_mode 1) of every cell and the stored levels:
    the levels' partition function, a file's (the CO of "linelist", with
    10 levels of 41 and a linelist species that has no levels), levels 1,
    2, 4, 5 of a CO whose ground state is not at 0, and the warning or stop
    at the edges of the table. Bitwise on cpu (binary output, doubles)."""
    engine = "cpu" if BACKEND == "fortran" else BACKEND
    model, temp = CASES[case]
    out, text = {}, {}
    for be in ("fortran", engine):
        d = prepare(
            model,
            tmp_path / be,
            compute_backend=be,
            lines_mode=1,
            tgas_eq_tdust=0,
            rto_style=3,  # doubles
        )
        if temp:
            gas_temperature(d, temp)
        if model == "run_ppdisk_simple_1_line":  # calcpop reads it too
            n = int((d / "numberdens_co.inp").read_text().split()[1])
            (d / "dust_temperature.dat").write_text(
                f"1\n{n}\n1\n" + "30.\n" * n
            )
        if case in ("linelist", "subset"):
            (linelist if case == "linelist" else shifted_levels)(d)
            (d / "radmc3d.inp").write_text(
                (d / "radmc3d.inp").read_text() + "lines_autosubset = 0\n"
            )
        if case == "cold":
            (d / "partitionfunction_co.inp").write_text(
                "1\n3\n5.0 2.2\n50.0 18.4\n500.0 181.0\n"
            )
        r = run([radmc3d, "calcpop", "writepop", "setthreads", "4"], d)
        text[be] = [
            x for x in r.stdout.splitlines() if "WARNING" in x or "ERROR" in x
        ]
        note = "the populations are computed in Fortran"
        assert (note in r.stdout) == (be != "fortran" and case == "hot")
        if case == "hot":
            assert "Temperature out of range" in r.stdout, r.stdout[-2000:]
            continue
        assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
        out[be] = (d / "levelpop_co.bdat").read_bytes()
    assert text[engine] == text["fortran"]
    if case == "cold":
        assert any("WARNING" in x for x in text[engine])
    if case == "hot":
        return
    if engine != "cuda":
        assert out[engine] == out["fortran"]
    else:
        # 8-byte items: the integer header compares as equal bits
        a, b = (np.frombuffer(out[k], float) for k in ("fortran", engine))
        np.testing.assert_allclose(b, a, rtol=1e-12, atol=0)


AU = 1.496e13
CX = [-5 + i for i in range(11)]  # cubic cells, in AU
# A grid: coordinate system, interfaces, oct-tree
NLTE_GRIDS = {
    "cart": (0, [CX, CX, CX], False),
    "cart2d": (0, [CX, CX, CX[:2]], False),
    "cell": (0, [CX[:2]] * 3, False),  # x used, no neighbours: Fortran warns
    "sphere": (100, SPHER["sphere"], False),
    "disc2d": (100, SPHER["disc2d"], False),
    **{k: (*v, True) for k, v in OCTREES.items()},
}


def cellfile(d, name, rows, ncomp=None):
    """A cell file with iformat 1 and the cells' rows"""
    head = ["1", str(len(rows))] + ([str(ncomp)] if ncomp else [])
    (d / name).write_text("\n".join(head + list(rows)) + "\n")


def nlte_model(
    d, grid, co=1.0, temp=None, partners=("p-h2", "o-h2"), calm=None, **inp
):
    """CO with collision partners on grid (NLTE_GRIDS), lengths in AU:
    densities, temperatures (10-300 K, or temp(i, t)), a velocity of
    +-1 km/s per component varying from cell to cell (the LVG gradient
    takes only dv_x/dx, dv_y/dy, dv_z/dz: a rotation has none), 0.1 km/s
    microturbulence; cells i with calm(i) (a velocity) expand, with partners
    1e4 times denser (close to LTE: no masers); radmc3d.inp keys inp."""
    coord, xi, tree = NLTE_GRIDS[grid]
    xi = [
        [v * AU for v in x] if coord < 100 or k == 0 else x
        for k, x in enumerate(xi)
    ]
    if tree:
        write_octree(d, coord, xi)
        n = int((d / "amr_grid.inp").read_text().split("\n")[6].split()[1])
    else:
        write_grid(d, xi, coord)
        n = int(np.prod([len(x) - 1 for x in xi]))
        if grid == "cell":
            t = (d / "amr_grid.inp").read_text().split("\n")
            t[4] = "1 0 0"
            (d / "amr_grid.inp").write_text("\n".join(t))
    src = prepare("run_lines_lte_3d_1", d.parent / f"{d.name}_src", **inp)
    for f in (
        "molecule_co.inp",
        "dustkappa_silicate.inp",
        "dustopac.inp",
        "wavelength_micron.inp",
        "radmc3d.inp",
    ):
        (d / f).write_bytes((src / f).read_bytes())
    u = [(i * 7919 % n) / n for i in range(n)]
    cellfile(d, "dust_density.inp", [f"{1e-20 * (1 + x):.6e}" for x in u], 1)
    cellfile(d, "dust_temperature.dat", ["30."] * n, 1)  # calcpop reads it
    cellfile(d, "numberdens_co.inp", [f"{26 * co * (1 + x):.6e}" for x in u])
    for p, f in (("p-h2", 160), ("o-h2", 490)):
        cellfile(
            d,
            f"numberdens_{p}.inp",
            [
                f"{f * (2 - x) * (1e4 if calm and calm(i) else 1):.6e}"
                for i, x in enumerate(u)
            ],
        )
    t = [10 + 290 * x for x in u]
    cellfile(
        d,
        "gas_temperature.inp",
        [f"{temp(i, v) if temp else v:.6e}" for i, v in enumerate(t)],
    )
    v = [
        " ".join(
            f"{1e5 * ((i * m) % q - q // 2) / (q // 2):.6e}"
            for m, q in ((7919, 101), (104729, 97), (1299709, 89))
        )
        if not (calm and calm(i))
        else " ".join(f"{x:.6e}" for x in calm(i))
        for i in range(n)
    ]
    cellfile(d, "gas_velocity.inp", v)
    cellfile(d, "microturbulence.inp", ["1.0e4"] * n)
    (d / "lines.inp").write_text(
        f"2\n1\nco leiden 0 0 {len(partners)}\n" + "\n".join(partners) + "\n"
    )
    return d, n


def escprob(d):
    n = int((d / "gas_temperature.inp").read_text().split()[1])
    cellfile(
        d,
        "escprob_lengthscale.inp",
        [f"{AU * (0.3 + (i * 31 % 17) / 17):.6e}" for i in range(n)],
    )


def two_molecules(d):
    """A second molecule (CO's data as "xco") with one partner, o-h2"""
    (d / "molecule_xco.inp").write_bytes((d / "molecule_co.inp").read_bytes())
    t = (d / "numberdens_co.inp").read_text().split("\n")
    (d / "numberdens_xco.inp").write_text("\n".join(t))
    (d / "lines.inp").write_text(
        "2\n2\nco leiden 0 0 2\np-h2\no-h2\nxco leiden 0 0 1\no-h2\n"
    )


# grid, lines_mode, radmc3d.inp keys, setup, what Fortran does
NLTE = {
    "lvg": ("cart", 3, {}, None, None),
    "thin": ("cart", 4, {}, None, None),
    "escprob": ("cart", 3, {}, escprob, None),
    "thick": ("cart", 3, {"co": 30.0}, None, None),
    "cell": ("cell", 3, {}, None, None),
    "keys": (
        "cart",
        3,
        {"lines_tbg": 10.0, "lines_nonlte_convcrit": 3e-3},
        None,
        None,
    ),
    "cart2d": ("cart2d", 3, {}, None, None),
    "sphere": ("sphere", 3, {}, None, None),
    "disc2d": ("disc2d", 3, {}, None, None),
    "tree": ("cart3d", 3, {}, None, None),
    "tree2d": ("cart2d", 3, {}, None, None),
    "treespher": ("spher3dx", 3, {}, None, None),
    "tree1d": ("spher1d", 3, {}, None, None),
    "molecules": ("cart", 3, {}, two_molecules, None),
    "cold": (
        "cart",
        3,
        {"temp": lambda i, t: 2.0 if i % 9 == 0 else t},
        None,
        None,
    ),
    # few iterations: cells that do not converge, redone in Fortran with
    # its slow solver, or where Fortran stops
    "slow": (
        "cart",
        3,
        {
            "co": 30.0,
            "lines_nonlte_maxiter": 8,
            "lines_slowlvg_as_alternative": 1,
        },
        None,
        None,
    ),
    "fails": (
        "cart",
        3,
        {"co": 30.0, "lines_nonlte_maxiter": 8},
        None,
        "LVG FAILURE",
    ),
    "hot": (
        "cart",
        3,
        {"temp": lambda i, t: 3e3 if i == 500 else t},
        None,
        "Temperature out of range in collisional",
    ),
}


@pytest.mark.parametrize("case", NLTE)
def test_nltepop(case, radmc3d, tmp_path):
    """Non-LTE populations (lines_mode 3: LVG, 4: optically thin) == Fortran's,
    on regular Cartesian and spherical grids and oct-trees (1-D to 3-D:
    the velocity gradient from the neighbours, coarser or refined), with an
    escape length, optically thick, with two molecules, below a collision
    table; cells that do not converge (Fortran's slow solver, or its
    stop), beyond a table (Fortran stops). Bitwise on cpu; on cuda 1e-12
    but in cells whose iteration count differs (counted, few)."""
    engine = "cpu" if BACKEND == "fortran" else BACKEND
    grid, mode, keys, setup, stops = NLTE[case]
    keys = dict(keys)
    model = {k: keys.pop(k) for k in ("co", "temp") if k in keys}
    out, text = {}, {}
    for be in ("fortran", engine):
        d, n = nlte_model(
            tmp_path / be,
            grid,
            compute_backend=be,
            lines_mode=mode,
            rto_style=3,
            **model,
            **keys,
        )
        if setup:
            setup(d)
        r = run([radmc3d, "calcpop", "writepop", "setthreads", "4"], d)
        keep = (
            "WARNING",
            "Warning",
            "ERROR",
            "iterations",
            "populated",
            "FAILURE",
        )
        text[be] = [
            x for x in r.stdout.splitlines() if any(k in x for k in keep)
        ]
        if stops:
            assert stops in r.stdout, r.stdout[-2000:]
            if case == "hot":
                assert ("collision table" in r.stdout) == (be != "fortran")
            continue
        assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
        assert "populations are computed in Fortran" not in r.stdout
        files = [p.read_bytes() for p in sorted(d.glob("levelpop_*.bdat"))]
        # every species' file whole (a second one stopped once after its
        # header)
        assert files and all(len(f) > 8 * n for f in files), r.stdout[-3000:]
        out[be] = b"".join(files)
    if stops:
        return
    if engine != "cuda":
        assert text[engine] == text["fortran"]
        assert out[engine] == out["fortran"]
        return
    # cuda: the populations of the cells whose iteration count differs
    # from Fortran's differ up to the convergence criterion
    a, b = (np.frombuffer(out[k], float) for k in ("fortran", engine))
    rel = np.abs(b - a) / np.maximum(np.abs(a), 1e-300)
    bad = rel > 1e-12
    assert bad.sum() <= max(41, 0.01 * a.size), bad.sum()
    assert rel.max() < 0.1, rel.max()
    strip = [x for x in text["fortran"] if "iterations" not in x]
    assert [x for x in text[engine] if "iterations" not in x] == strip


@pytest.mark.parametrize("mode", [3, 4])
def test_partner_names(mode, radmc3d, tmp_path):
    """A species' collision partners are found by their names: a second
    molecule with o-h2 only gets o-h2's densities (Fortran gave it
    p-h2's, the run's first partner name), so its populations are those
    of a run with that molecule alone. Fortran and the engine."""
    engine = "cpu" if BACKEND == "fortran" else BACKEND
    for be in ("fortran", engine):
        pop = {}
        for case in ("both", "alone"):
            d, _ = nlte_model(
                tmp_path / f"{be}_{case}",
                "cart",
                compute_backend=be,
                lines_mode=mode,
                rto_style=3,
            )
            two_molecules(d)
            if case == "alone":
                (d / "lines.inp").write_text("2\n1\nxco leiden 0 0 1\no-h2\n")
            r = run([radmc3d, "calcpop", "writepop", "setthreads", "4"], d)
            assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
            pop[case] = (d / "levelpop_xco.bdat").read_bytes()
        assert pop["both"] == pop["alone"], be


def popvalues(f):
    """The populations of a levelpop file (.dat, .udat or .bdat)"""
    b = f.read_bytes()
    if f.suffix == ".dat":
        t = b.split()
        return np.array(t[3 + int(t[2]) :], float)
    if f.suffix == ".bdat":
        h = np.frombuffer(b[:32], np.int64)  # 1, precision, cells, levels
        dt = np.float32 if h[1] == 4 else np.float64
        return np.frombuffer(b[32 + 8 * h[3] :], dt).astype(float)
    recs, i = [], 0  # Fortran records: length, data, length
    while i < len(b):
        n = int(np.frombuffer(b[i : i + 4], np.int32)[0])
        recs.append(b[i + 4 : i + 4 + n])
        i += n + 8
    return np.frombuffer(b"".join(recs[4:]), float)


# populations, rto_style, rto_single, NLTE grid (None: LTE), command
WRITEPOP = {
    "lte-ascii": (1, 0, None, "calcpop"),
    "lte-udat": (2, 0, None, "calcpop"),
    "lte-single": (3, 1, None, "calcpop"),
    "lvg-ascii": (1, 0, "cart", "calcpop"),
    "lvg-udat": (2, 0, "cart", "calcpop"),
    "lvg-single": (3, 1, "cart", "calcpop"),
    "tree-ascii": (1, 0, "cart3d", "calcpop"),
    "lte-image": (1, 0, None, "image iline 2 widthkms 3 linenlam 4 npix 8"),
    "lvg-image": (3, 0, "cart", "image iline 2 widthkms 3 linenlam 4 npix 8"),
}


@pytest.mark.parametrize("case", WRITEPOP)
def test_writepop(case, radmc3d, tmp_path):
    """writepop's files == Fortran's in every format (text, Fortran records,
    binary in single precision), for LTE and LVG populations, on an
    oct-tree, and after an image (the populations it stored). Bitwise on
    cpu; on cuda within what the file keeps (6 digits, a float), the LVG
    cells whose iteration count differs counted (test_nltepop)."""
    engine = "cpu" if BACKEND == "fortran" else BACKEND
    style, single, grid, cmd = WRITEPOP[case]
    keys = {"rto_style": style, "rto_single": single}
    out = {}
    for be in ("fortran", engine):
        if grid:
            d, _ = nlte_model(
                tmp_path / be, grid, compute_backend=be, lines_mode=3, **keys
            )
        else:
            d = prepare(
                R3,
                tmp_path / be,
                compute_backend=be,
                lines_mode=1,
                tgas_eq_tdust=0,
                **keys,
            )
        r = run([radmc3d, *cmd.split(), "writepop", "setthreads", "4"], d)
        assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
        out[be] = next(d.glob("levelpop_co.*"))
    if engine != "cuda":
        assert out[engine].read_bytes() == out["fortran"].read_bytes()
        return
    a, b = (popvalues(out[k]) for k in ("fortran", engine))
    rtol = 1e-5 if style == 1 else 2.4e-7 if single else 1e-12
    rel = np.abs(b - a) / np.maximum(np.abs(a), 1e-300)
    bad = rel > rtol
    if not grid:
        assert not bad.any(), rel.max()
        return
    assert bad.sum() <= max(41, 0.01 * a.size), bad.sum()
    assert rel.max() < 0.1, rel.max()


def autosubset_off(d):
    with open(d / "radmc3d.inp", "a") as f:
        f.write("lines_autosubset = 0\n")


def with_linelist(temp=None, only=False):
    """linelist(d) (its xy line 2 in a CO 2-1 cube), only: without CO (a
    linelist's lines are active only without species with level data),
    and gas temperatures temp(i, t)"""

    def setup(d):
        linelist(d)
        autosubset_off(d)
        if only:
            (d / "lines.inp").write_text("2\n1\nxy linelist 0 0 0\n")
        if temp:
            gas_temperature(d, temp)

    return setup


def maser(d):
    """Populations from a file (lines_mode 50): levels 1-3 grow 3.5 times a
    level (lines 1 and 2 maser), the others are 1"""
    n = int((d / "numberdens_co.inp").read_text().split()[1])
    row = " ".join(str(p) for p in [10, 35, 122.5] + [1] * 38)
    head = ["1", str(n), "41", " ".join(str(k + 1) for k in range(41))]
    (d / "levelpop_co.dat").write_text("\n".join(head + [row] * n) + "\n")


R3 = "run_lines_lte_3d_1"
DC = {"inp": {"catch_doppler_resolution": 0.02}}  # sub-steps (0.2: none in R3)
C = "image iline 2 widthkms 3 linenlam 12 incl 60 phi 30 npix 16"
LINE_IMAGES = [
    (R3, C, {}),
    (R3, "image iline 1 npix 16", {}),
    ("run_lines_lte_3d_2", C, {"inp": {"tgas_eq_tdust": 1}}),
    (
        "run_lines_lte_3d_3",
        "image iline 1 widthkms 6 linenlam 12 incl 30 npix 16",
        {},
    ),
    (
        "run_ppdisk_simple_1_line",
        "image iline 2 widthkms 6 linenlam 10 incl 50 phi 30 npix 16",
        {},
    ),
    (R3, C + " stokes", {}),
    (R3, C + " tracetau", {}),
    (R3, "tausurf 1 iline 2 widthkms 3 linenlam 6 incl 60 npix 16", {}),
    (
        "run_ppdisk_simple_1_line",
        "image circ iline 2 widthkms 6 linenlam 6 incl 50",
        {},
    ),
    (R3, "image lambda 1300.4 incl 60 npix 16 noline", {}),
    (R3, C, {"inp": {"lines_mode": -1}}),
    (R3, C, {"setup": with_linelist()}),
    (R3, C, {"setup": with_linelist(only=True)}),
    (R3, C, {"inp": {"lines_mode": -1}, "setup": with_linelist()}),
    # nostar: Fortran's star rays would warn too
    (
        R3,
        C + " nostar",
        {"inp": {"lines_mode": 50}, "setup": maser, "warns": "masering"},
    ),
    (
        R3,
        C + " nostar",
        {
            "setup": with_linelist(
                lambda i, t: 1.0 if i % 5 == 0 else t, only=True
            ),
            "warns": "dropped below table",
        },
    ),
    (
        R3,
        C,
        {
            "setup": with_linelist(lambda i, t: 5e3 if i == 100 else t),
            "stops": "Temperature out of range",
        },
    ),
    (
        R3,
        C,
        {
            "inp": {"lines_profile": 1},
            "fortran": "the Voigt profile without "
            "userdef_compute_lorentz_delta",
        },
    ),
    # Doppler catching (second order, sub-steps where a line shifts across
    # a channel), and where Fortran stops on more than 10000 of them
    (R3, C + " doppcatch", {}),
    (R3, C + " doppcatch stokes", {}),
    # nostar: Fortran's star rays would warn too
    (
        R3,
        C + " doppcatch nostar",
        {"inp": {"lines_mode": 50}, "setup": maser, "warns": "masering"},
    ),
    (R3, C + " doppcatch tracetau", DC),
    (R3, "tausurf 1 iline 2 widthkms 3 linenlam 6 incl 60 npix 16 dcatch", DC),
    (R3, C + " doppcatch", {"inp": {"lines_mode": -1}}),
    # cuda: 5e-12 of the maximum; the second-order step's
    # e1 = dtau - (1 - exp(-dtau)) cancels for small dtau, so the device's
    # exp (its last bit) grows (one ulp of it on cpu: 1e-9)
    (R3, C + " doppcatch", {"setup": with_linelist(), "cuda_floor": 1e-10}),
    (R3, C + " doppcatch", DC),
    (R3, C + " doppcatch stokes", DC),
    (
        R3,
        C + " doppcatch",
        {
            "inp": {"catch_doppler_resolution": 1e-5},
            "stops": "10000 refinement",
        },
    ),
    # second order: the lines are in Fortran's values at the corners
    (R3, C + " secondorder", {}),
    (R3, C + " secondorder", {"inp": {"lines_mode": -1}}),
]


def hubble(i):
    """At x > 0 of "cart" (cell i) an expansion, 1 km/s per 5 AU"""
    ix, iy, iz = i % 10, i // 10 % 10, i // 100
    if ix >= 5:
        return [2e4 * (k - 4.5) for k in (ix, iy, iz)]


def fly(grid, mode, **kw):
    """nlte_model(grid) with lines_mode mode (-3, -4: on the fly)"""

    def model(d, **inp):
        nlte_model(d, grid, lines_mode=mode, **kw, **inp)

    model.__name__ = f"{grid}{mode}"
    return model


CN = "image iline 2 widthkms 2 linenlam 8 incl 50 phi 20 npix 12"
LINE_IMAGES += [
    (fly("cart3d", -3), CN + " secondorder", {}),
    (fly("spher3dx", 1), CN + " secondorder", {}),
    (fly("cart3d", -3), CN + " doppcatch", {}),
    # a tau surface inside sub-steps (R3 is too thin)
    (fly("cart3d", -3), "tausurf 0.1" + CN[5:] + " dcatch", {}),
    (fly("spher3dx", 1), CN + " doppcatch", {}),
    # the default (empty) hooks: Fortran reads what nothing set
    (
        fly("cart", -2),
        CN,
        {"fortran": "the default userdef_compute_levelpop"},
    ),
    (fly("cart", -3), CN, {"warns": "asering"}),
    # rays only through cells without masers (others have): no warning
    (
        fly("cart", -3, calm=hubble),
        "image iline 2 widthkms 2 linenlam 4 incl 0 npix 2 nostar "
        "zoomau 3.4 3.6 0.4 0.6",
        {},
    ),
    (fly("cart", -4), CN, {}),
    (fly("cart", -3), CN, {"setup": escprob}),
    (fly("cart3d", -3), CN, {}),
    (fly("spher3dx", -4), CN, {}),
    # cells that do not converge: Fortran's slow solver
    (
        fly("cart", -3, co=30.0),
        CN,
        {
            "inp": {
                "lines_nonlte_maxiter": 8,
                "lines_slowlvg_as_alternative": 1,
            },
            "fortran": "non-LTE populations Fortran computes itself",
        },
    ),
]


@pytest.mark.parametrize("model, command, keys", LINE_IMAGES)
def test_line_image(model, command, keys, radmc3d, tmp_path):
    """Line images (lines_serial_addto_jnu_alpnu) on the engine == Fortran's:
    a cube and a single channel of a 3-D Cartesian model, with dust (gas
    temperature = dust's), narrow lines on a steep velocity gradient, a
    spherical disc (v_r, v_theta, v_phi), Stokes vectors, the optical depth,
    the tau surface, a circular image, noline; populations stored (LTE), on
    the fly (lines_mode -1), of linelist species (their partition function
    per segment; three overlapping lines), from a file that masers
    (Fortran's warning); temperatures below and beyond the linelist's
    partition table (warning; Fortran stops); second order and Doppler
    catching (sub-steps, Fortran's stop on too many). Handed back: Voigt
    without userdef_compute_lorentz_delta, the default -2 hook."""
    compare(radmc3d, model, command, keys, tmp_path)


# Hooks for lines: a Lorentz width per cell (Voigt's regions y < 0.75 to
# > 15, with the temperature Fortran sets before the call), the
# populations of lines_mode -10, and of -2: cell-local, or with the
# command-line option examplecomlinopt depending on the position (then
# the device hook below, the same formula)
HOOKS = {
    # lines_mode -10 reads no line data: the model does
    "userdef_prep_model": """
subroutine userdef_prep_model()
  implicit none
  if(lines_mode.eq.-10) call read_linedata(1)
end subroutine userdef_prep_model""",
    "userdef_compute_levelpop": """
subroutine userdef_compute_levelpop(ispec,nlevels,index,x,y,z, &
                                    numberdens,levelpop)
  implicit none
  integer :: ispec,nlevels,index,ilev
  double precision :: x,y,z,numberdens,levelpop(nlevels),w
  w = 1.d0
  if(userdef_examplevariable.eq.1) w = 1.d0/(1.d0+(x*x+y*y+z*z)/1d28)
  do ilev=1,nlevels
     levelpop(ilev) = numberdens*w/dble(ilev*ilev)
  enddo
end subroutine userdef_compute_levelpop""",
    "userdef_general_compute_levelpop": """
subroutine userdef_general_compute_levelpop(ray_index, levelpop)
  implicit none
  integer :: ray_index,ilev
  double precision :: &
       levelpop(1:lines_nrlevels_subset_max,1:lines_nr_species)
  do ilev=1,lines_nrlevels_subset_max
     levelpop(ilev,1) = 1d-3*exp(-0.2d0*ilev)* &
          (1.d0+gastemp(ray_index)/100.d0)
  enddo
end subroutine userdef_general_compute_levelpop""",
    "userdef_compute_lorentz_delta": """
subroutine userdef_compute_lorentz_delta(ray_index)
  implicit none
  integer :: ray_index
  lines_ray_lorentz_delta(1) = 1d4*3.d0**mod(ray_index,7)* &
       (1.d0+lines_ray_temp(1)/300.d0)
end subroutine userdef_compute_lorentz_delta""",
}
DEVICE = """
RADMC_HD double radmc_userdef_levelpop(int, int ilevel, int, double x,
    double y, double z, double numberdens) {
    const double w = 1.0 / (1.0 + (x * x + y * y + z * z) / 1e28);
    return numberdens * w / double(ilevel * ilevel);
}
"""
CW = "image iline 2 widthkms 8 linenlam 16 incl 50 phi 20 npix 12"


@pytest.mark.userdef
def test_userdef_lines(tmp_path):
    """The hooks of line images, from a model's userdef_module.f90: the
    Voigt profile (userdef_compute_lorentz_delta per cell; stored and
    on-the-fly LTE populations, LVG), lines_mode -10
    (userdef_general_compute_levelpop per cell), -2 (userdef_compute_
    levelpop: per cell if it does not depend on the position, else the
    C++ device hook radmc_userdef_levelpop per segment). Bitwise on cpu."""
    m = (conftest.ROOT / "src" / "userdef_module.f90").read_text()
    for name, code in HOOKS.items():
        i = m.index(f"subroutine {name}(")
        code = code.lstrip("\n")
        j = m.index(f"end subroutine {name}") + len(f"end subroutine {name}")
        m = m[:i] + code + m[j:]
    (tmp_path / "userdef_module.f90").write_text(m)
    (tmp_path / "device.hpp").write_text(DEVICE)
    radmc3d = userdef_build(
        tmp_path / "userdef_module.f90",
        tmp_path / "build",
        tmp_path / "device.hpp",
    )
    sub = {"lines_autosubset": 0}
    cases = [
        (fly("cart", 1), CW, {"inp": {"lines_profile": 1}}),
        (fly("cart", -1), CW, {"inp": {"lines_profile": 1}}),
        (fly("cart", -3), CW, {"inp": {"lines_profile": 1}}),
        (fly("cart3d", 1), CW + " doppcatch", {"inp": {"lines_profile": 1}}),
        (fly("cart3d", 1), CW, {"inp": {"lines_profile": 1}}),
        (fly("cart", -10), CN, {"inp": sub}),
        (fly("cart", -2), CN, {}),
        (fly("cart", -2), CN + " examplecomlinopt", {}),
        (fly("spher3dx", -2), CN + " examplecomlinopt", {}),
    ]
    for k, (model, cmd, keys) in enumerate(cases):
        (tmp_path / str(k)).mkdir()
        compare(radmc3d, model, cmd, keys, tmp_path / str(k))
