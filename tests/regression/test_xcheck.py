import math
import random
import re
import shutil

import pytest
from conftest import prepare, run, thicken

# Models with a regular grid, Cartesian and spherical (1-D to 3-D)
MODELS = [
    "run_simple_1",
    "run_spher1d_1",
    "run_spher2d_1",
    "run_spher2d_1_nomirror",
    "run_ppdisk_simple_1",
    "run_simple_1_thermbc",
]
# Oct-trees: coordinate system and base grid interfaces. Fortran wants
# cubic cells in Cartesian grids, and theta = pi/2 if theta crosses it.
# Odd numbers, so that halving them rounds (bounds are compared bitwise).
PI = math.pi
X = [-0.11 + 0.37 * i for i in range(5)]
Y = [-0.555, -0.185, 0.185, 0.555]
R = [1.3, 2.9, 5.1, 7.7]
OCTREES = {
    "cart3d": (0, [X[:4], X, X[:3]]),
    "cart2d": (0, [X[:4], X, X[:2]]),
    # cell centres at exactly 0 (Fortran's tie offsets matter there)
    "cart0": (0, [Y, Y, Y[:3]]),
    # mirror symmetry (theta up to pi/2) and cyclic phi
    "spher3d": (100, [R, [0, 0.3, PI / 2], [0, 2.1, 2 * PI]]),
    "spher2d": (100, [R, [0, 0.7, PI / 2, 2.6, PI], [0, 2 * PI]]),
    "spher1d": (100, [R + [9.4, 11.3], [0, PI], [0, 2 * PI]]),
    # across the equator (no mirror), cyclic phi; Fortran's phi faces are
    # lines through the axis, so its phi cells must be narrower than pi
    "spher3dx": (100, [R, [0, 0.7, PI / 2, 2.6, PI], [0, 2.1, 4.2, 2 * PI]]),
    # mirror symmetry at the equator (theta ends at pi/2)
    "spher3dm": (100, [R, [0, 0.7, PI / 2], [0, 2.1, 4.2, 2 * PI]]),
}
# Layered grids (amr_style = 10): layers "parent ix iy iz nx ny nz", nested
# three levels deep, one at the edge of the grid (and of cyclic phi).
# Fortran wants an even number of base cells in each dimension.
LAYERS = {
    "cart3d": (
        0,
        [X, X, X[:3]],
        ["0 2 1 1 2 3 2", "1 2 3 2 2 2 1", "0 1 4 1 1 1 1", "2 1 1 1 1 2 2"],
    ),
    "spher3d": (
        100,
        [R + [9.4], [0, 0.3, PI / 2], [0, 2.1, 2 * PI]],
        ["0 2 1 2 2 2 1", "1 3 1 1 1 2 2", "2 1 1 1 2 1 1"],
    ),
}

# Regular Cartesian grids (Fortran wants cubic cells): 0 as an interface,
# 2-D and 1-D
Z = [0.37 * i for i in range(-2, 3)]
CART = {
    "zero": [Z, Z, Z[:3]],
    "regular2d": [X, X[1:], X[:2]],
    "regular1d": [X] + [X[:2]] * 2,
}

# Regular spherical grids without mirror symmetry: theta and phi edges
# inside (0, pi) and (0, 2 pi), and the full sphere with cyclic phi
SPHER = {
    "wedge": [R, [0.3, 0.9, PI / 2, 2.0, 2.6], [0.4, 1.7, 3.1]],
    "sphere": [R, [0, 0.7, PI / 2, 2.6, PI], [0, 2.1, 4.0, 2 * PI]],
    "cap": [R, [0.2, 0.6, 1.1], [0, 1.3, 2.9, 4.4, 2 * PI]],
    # mirror symmetry at the equator (theta ends at pi/2)
    "mwedge": [R, [0.3, 0.9, PI / 2], [0.4, 1.7, 3.1]],
    "msphere": [R, [0, 0.7, 1.2, PI / 2], [0, 2.1, 4.0, 2 * PI]],
    # axisymmetric (one phi cell): 2-D
    "disc2d": [R, [0, 0.7, 1.2, PI / 2, 2.0, PI], [0, 2 * PI]],
}


def write_grid(d, xi, coord=0):
    """amr_grid.inp of a regular grid with interfaces xi."""
    lines = [1, 0, coord, 0, " ".join(str(int(len(x) > 2)) for x in xi)]
    lines += [" ".join(str(len(x) - 1) for x in xi)]
    lines += [" ".join(map(repr, map(float, x))) for x in xi]
    d.mkdir()
    (d / "amr_grid.inp").write_text("\n".join(map(str, lines)) + "\n")
    return d


def write_octree(d, coord, xi, layers=None, levels=3, p=0.4, seed=1):
    """amr_grid.inp on the base grid with interfaces xi: the given layers,
    or else a random oct-tree, each node refined with probability p, down
    to `levels` levels."""
    rng = random.Random(seed)
    active = [len(x) > 2 for x in xi]
    flags = []  # depth first: 1 = refined, 0 = leaf

    def node(level):
        flags.append(int(level < levels and rng.random() < p))
        for _ in range(2 ** sum(active) if flags[-1] else 0):
            node(level + 1)

    if not layers:
        for _ in range(math.prod(len(x) - 1 for x in xi)):
            node(0)
    lines = [1, 10 if layers else 1, coord, 0]
    lines += [" ".join(str(int(a)) for a in active)]
    lines += [" ".join(str(len(x) - 1) for x in xi)]
    if layers:
        lines += [f"{levels} {len(layers)}"]
    else:
        lines += [f"{levels} {flags.count(0)} {len(flags)}"]
    lines += [" ".join(map(repr, map(float, x))) for x in xi]
    lines += layers or flags
    d.mkdir()
    (d / "amr_grid.inp").write_text("\n".join(map(str, lines)) + "\n")
    return d


def mc_grid(d, name, model, **keys):
    """model's stars and dust on grid name of OCTREES (oct-trees) or SPHER
    (regular spherical), its lengths in AU (so that the temperatures fit
    the tables), one density per cell."""
    coord, xi = (
        OCTREES[name]
        if name in OCTREES
        else PARALLEL.get(name, (100, SPHER.get(name)))
    )
    au = 1.496e13
    xi = [
        [v * au if abs(v) < 1e80 else v for v in x]
        if coord < 100 or k == 0
        else x
        for k, x in enumerate(xi)
    ]
    if name in OCTREES:
        write_octree(d, coord, xi)
        n = int((d / "amr_grid.inp").read_text().split("\n")[6].split()[1])
    else:
        write_grid(d, xi, coord)
        n = math.prod(len(x) - 1 for x in xi)
    src = prepare(model, d.parent / f"{d.name}_model", **keys)
    skip = ("amr_grid.inp", "dust_density.inp")
    skip += ("stars.inp",) if name in PARALLEL else ()  # Fortran stops
    for f in src.iterdir():
        if f.is_file() and f.name not in skip:
            shutil.copy(f, d / f.name)
    rho = [1e-16 * (1 + i * 7919 % n / n) for i in range(n)]
    (d / "dust_density.inp").write_text(
        "\n".join(map(str, [1, n, 1, *rho])) + "\n"
    )
    return d


def xcheck(radmc3d, d, what="grid", ok="volume mismatches:            0", *a):
    exe = radmc3d.parent / f"xcheck_{what}"
    if not exe.is_file():
        pytest.skip(f"{exe.name} not built (configure with -DBUILD_TESTING=ON)")
    r = run([exe, *a], d)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    assert ok in r.stdout, r.stdout[-2000:]
    return r.stdout


@pytest.mark.fortran
@pytest.mark.parametrize("model", MODELS)
def test_grid(model, radmc3d, tmp_path):
    """The engine's grid == Fortran's: cell volumes and point location."""
    xcheck(radmc3d, prepare(model, tmp_path / model))


@pytest.mark.fortran
@pytest.mark.amr
@pytest.mark.parametrize("name", OCTREES)
def test_octree(name, radmc3d, tmp_path):
    """Also leaf bounds and neighbours, on random oct-trees."""
    out = xcheck(radmc3d, write_octree(tmp_path / name, *OCTREES[name]))
    assert "neighbour mismatches:            0" in out, out[-2000:]


@pytest.mark.fortran
@pytest.mark.layers
@pytest.mark.parametrize("name", [*LAYERS, "run_simple_1_layers"])
def test_layers(name, radmc3d, tmp_path):
    """As test_octree, on layered grids (Fortran turns them into trees)."""
    d = tmp_path / name
    if name in LAYERS:
        write_octree(d, *LAYERS[name])
    else:
        prepare(name, d)
    out = xcheck(radmc3d, d)
    assert "neighbour mismatches:            0" in out, out[-2000:]


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model",
    [
        "run_simple_1",
        "run_simple_1_twodustspec",
        "run_spher2d_1",
        "run_ppdisk_simple_1",
        "run_simple_1_layers",
    ],
)
def test_fields(model, radmc3d, tmp_path):
    """The engine reads the cell fields in place; device copies are
    uploaded again only after a change is exported."""
    d = prepare(model, tmp_path / model)
    xcheck(radmc3d, d, "fields", "field mismatches:            0")


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model",
    [
        "run_simple_1",
        "run_simple_1_twodustspec",
        "run_simple_2_scatiso",
        "run_simple_2_scatmat",
        "run_spher1d_1",
        "run_ppdisk_simple_1",
    ],
)
def test_dust(model, radmc3d, tmp_path):
    """The engine's opacities == find_dust_kappa_interpol (abs, scat, g)."""
    d = prepare(model, tmp_path / model)
    xcheck(radmc3d, d, "dust", "kappa mismatches:            0")


def add_sources(d, thermbc, spheres=True):
    """Adds every kind of source to the model in d: an external source,
    an internal heat source, two stellar-source templates (a blackbody
    and a spectrum), stars as spheres (if spheres) and, if thermbc, two
    thermal boundaries."""
    lam = (d / "wavelength_micron.inp").read_text().split()[1:]
    ncells = int((d / "dust_density.inp").read_text().split()[1])

    def write(name, *parts):
        (d / name).write_text("\n".join(map(str, parts)) + "\n")

    spec = [1e-20 * (1 + i % 5) for i in range(len(lam))]
    write("external_source.inp", 2, len(lam), *lam, *spec)
    write(
        "heatsource.inp",
        1,
        ncells,
        *[1e-12 * (1 + i % 7) for i in range(ncells)],
    )
    write(
        "stellarsrc_templates.inp",
        2,
        2,
        len(lam),
        *lam,
        -5000,
        7e10,
        2e33,
        *spec,
    )
    dens = [1e-30 * (1 + i % 3) for i in range(ncells)]
    write("stellarsrc_density.inp", 1, ncells, 2, *dens, *dens[::-1])
    with open(d / "radmc3d.inp", "a") as f:
        if spheres:
            f.write("istar_sphere = 1\n")
        if thermbc:
            f.write("thermal_boundary_xl = 50.\nthermal_boundary_zr = 80.\n")


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model, extra",
    [
        ("run_simple_1", False),
        ("run_simple_1", True),
        ("run_simple_1_thermbc", False),
        ("run_spher2d_1", False),
        ("run_spher2d_1", True),
        ("run_simple_1_layers", False),
    ],
)
def test_sources(model, extra, radmc3d, tmp_path):
    """The engine's source tables and totals == Fortran's, after
    montecarlo_compute_total_luminosities; with extra, all source kinds
    (thermal boundaries only in Cartesian grids)."""
    d = prepare(model, tmp_path / model)
    if extra:
        add_sources(d, thermbc="spher" not in model)
    out = xcheck(radmc3d, d, "sources", "table mismatches:            0")
    if extra:
        assert "extlum:            1  heatsource:            1" in out, out


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model", ["run_simple_1", "run_simple_1_twodustspec", "run_ppdisk_simple_1"]
)
def test_emission(model, radmc3d, tmp_path):
    """The engine's emission tables, and dust temperature from energy ==
    compute_dusttemp_energy_bd and compute_dusttemp_coupled_bd."""
    d = prepare(model, tmp_path / model)
    out = xcheck(radmc3d, d, "emission", "temperature mismatches:            0")
    assert "table mismatches:            0" in out, out


@pytest.mark.fortran
def test_align(radmc3d, tmp_path):
    """The engine's grain alignment fields and the tables montecarlo_init
    makes for aligned thermal emission == Fortran's. The monochromatic
    Monte Carlo needs its wavelengths and a dust temperature."""
    d = prepare("run_simple_1_align", tmp_path / "run_simple_1_align")
    (d / "mcmono_wavelength_micron.inp").write_text("4\n1.3\n10.\n100.\n850.\n")
    n = int((d / "dust_density.inp").read_text().split()[1])
    (d / "dust_temperature.dat").write_text(f"1\n{n}\n1\n" + "50.\n" * n)
    out = xcheck(radmc3d, d, "align", "align mismatches:            0")
    assert "mu:           20  freq:            4" in out, out


@pytest.mark.fortran
@pytest.mark.parametrize(
    "name",
    [
        "run_simple_1",
        *CART,
        "run_spher1d_1",
        "run_spher2d_1",
        "run_spher2d_1_nomirror",
        *SPHER,
    ],
)
def test_rays(name, radmc3d, tmp_path):
    """The engine's ray stepping on regular grids == Fortran's: the next
    cell, face crossed, position and (Cartesian) distance of every step."""
    d = tmp_path / name
    if name in CART:
        write_grid(d, CART[name])
    elif name in SPHER:
        write_grid(d, SPHER[name], coord=100)
    else:
        prepare(name, d)
    xcheck(radmc3d, d, "rays", "ray mismatches:            0")


@pytest.mark.fortran
@pytest.mark.amr
@pytest.mark.parametrize(
    "name",
    [
        "cart3d",
        "cart2d",
        "cart0",
        "spher1d",
        "spher2d",
        "spher3dx",
        "spher3dm",
        "layers",
        "run_simple_1_layers",
    ],
)
def test_rays_tree(name, radmc3d, tmp_path):
    """As test_rays, on oct-trees and layered grids."""
    d = tmp_path / name
    if name in OCTREES:
        write_octree(d, *OCTREES[name])
    elif name == "layers":
        write_octree(d, *LAYERS["cart3d"])
    else:
        prepare(name, d)
    xcheck(radmc3d, d, "rays", "ray mismatches:            0")


@pytest.mark.parametrize(
    "name",
    [
        "run_simple_1",
        "cart3d",
        "run_spher1d_1",
        "run_spher2d_1",
        "run_spher2d_1_nomirror",
        "sphere",
        "spher3dx",
        "spher3dm",
    ],
)
def test_rays_spheres(name, radmc3d, tmp_path):
    """As test_rays, with 4 stars as spheres (in, around and outside the
    grid; in spherical grids one central), rays aimed at them or starting
    inside them, and the star hit compared too."""
    d = tmp_path / name
    if name in OCTREES:
        write_octree(d, *OCTREES[name])
    elif name in SPHER:
        write_grid(d, SPHER[name], coord=100)
    else:
        prepare(name, d)
    xcheck(radmc3d, d, "rays", "ray mismatches:            0", "100000", "4")


def test_sphere(radmc3d, tmp_path):
    """The engine's crossing of a ray with a star sphere == Fortran's
    (amrray_find_crossing_with_sphere): distance and hit flag, bitwise."""
    xcheck(radmc3d, tmp_path, "sphere", "sphere mismatches:            0")


@pytest.mark.parametrize(
    "model",
    [
        "run_simple_1",
        "run_simple_1_twodustspec",
        "run_simple_2_scatmat",
        "run_spher2d_1",
    ],
)
def test_sample(model, radmc3d, tmp_path):
    """The engine's sampling primitives == montecarlo_module's on the same
    random numbers: directions, rotations, Henyey-Greenstein, tabulated
    phase function (scatmat) and re-emission frequency (two species)."""
    d = prepare(model, tmp_path / model)
    xcheck(radmc3d, d, "sample", "sample mismatches:            0")


# 1-D plane-parallel and 2-D pencil-parallel grids (coord 10, 20)
PARALLEL = {
    "pp1d": (10, [[-1e90, 1e90], [-1e90, 1e90], Z]),
    "pp2d": (20, [[-1e90, 1e90], Z, Z]),
}


@pytest.mark.parametrize(
    "name", ["run_simple_1", "run_spher2d_1", *PARALLEL, "cart3d", "spher3dx"]
)
def test_sample_pos(name, radmc3d, tmp_path):
    """Random positions in cells == montecarlo_random_pos_in_cell."""
    d = tmp_path / name
    if name in OCTREES:
        write_octree(d, *OCTREES[name])
    elif name in PARALLEL:
        write_grid(d, PARALLEL[name][1], coord=PARALLEL[name][0])
    else:
        prepare(name, d)
    xcheck(radmc3d, d, "sample", "sample mismatches:            0", "pos")


def add_illum(d, beams):
    """illum.inp with beams (inclination, phi in degrees, flux): fluxes
    per wavelength of wavelength_micron.inp, flux * (1, 2, 3, 1, ...)."""
    lam = (d / "wavelength_micron.inp").read_text().split()[1:]
    lines = [2, f"{len(beams)} {len(lam)}"]
    lines += [f"{float(i)} {float(p)}" for i, p, _ in beams] + lam
    for _, _, f in beams:
        lines += [f * (1 + i % 3) for i in range(len(lam))]
    (d / "illum.inp").write_text("\n".join(map(str, lines)) + "\n")


def write_stars(d, n=3):
    """n stars of different radii and temperatures: at the centre, a larger
    one far outside the grid, a smaller one off the centre (and off the
    midplane). On the z-axis in spherical grids."""
    t = (d / "stars.inp").read_text().split()
    nlam, r, m = int(t[2]), float(t[3]), t[4]
    spher = int((d / "amr_grid.inp").read_text().split()[2]) >= 100
    stars = [(r, 0, 0), (2 * r, 1e18, 0), (0.5 * r, 5 * r, 5 * r)][:n]
    if spher:
        stars = [(a, 0, x + z) for a, x, z in stars]
    lines = [2, f"{n} {nlam}"]
    lines += [f"{a!r} {m} {x!r} 0.0 {z!r}" for a, x, z in stars]
    lines += t[8 : 8 + nlam] + [-5780, -3000, -10000][:n]
    (d / "stars.inp").write_text("\n".join(map(str, lines)) + "\n")


@pytest.mark.parametrize(
    "model, nstars",
    [
        ("run_simple_1", 0),
        ("run_spher2d_1", 0),
        ("run_simple_1", 3),
        ("run_spher2d_1_nomirror", 2),
    ],
)
def test_emit(model, nstars, radmc3d, tmp_path):
    """The engine's photon launch from the stars == Fortran's on the same
    random numbers: star, position, direction, cell and frequency, point
    stars and spheres, weighted photons on and off; nstars stars (one far
    outside the grid: launched into the cone towards it) or the model's."""
    d = prepare(model, tmp_path / model)
    if nstars:
        write_stars(d, nstars)
    out = xcheck(radmc3d, d, "emit", "emit mismatches:            0")
    assert "fortran would stop:            0" in out, out


@pytest.mark.parametrize(
    "model, nstars, keys",
    [
        ("run_simple_1", None, {}),
        ("run_simple_1_twodustspec", None, {}),
        ("run_simple_2_scatiso", None, {}),
        ("run_simple_2_scatiso", None, {"mc_weighted_photons": 0}),
        ("run_simple_2_scatiso", 3, {}),
        ("run_simple_2_scatiso", 2, {"mc_weighted_photons": 0}),
        ("run_simple_2_scatiso", 0, {}),
        ("run_simple_2_scatiso", 3, {"cold": True}),
        (
            "run_simple_2_scatiso",
            None,
            {"mc_max_nr_scat_events": 2, "mc_scat_maxtauabs": 3},
        ),
        ("run_spher1d_1", None, {}),
        ("run_spher2d_1", None, {}),
        ("run_spher2d_1_nomirror", None, {}),
        ("cart3d", None, {}),
        ("spher3dm", None, {}),
        ("run_simple_2_scatiso", None, {"scattering_mode_max": 2}),
        ("run_simple_2_scatmat", None, {"scattering_mode_max": 3}),
        ("run_simple_2_scatmat", None, {"scattering_mode_max": 4}),
        ("run_simple_1_twodustspec", None, {"scattering_mode_max": 2}),
        ("spher3dx", None, {"scattering_mode_max": 2}),
        ("run_simple_2_scatmat", None, {"scattering_mode_max": 5}),
        ("cart3d", None, {"scattering_mode_max": 5}),
    ],
)
def test_mono(model, nstars, keys, radmc3d, tmp_path):
    """The engine's monochromatic Monte Carlo == do_monte_carlo_scattering,
    bitwise, on Fortran's random numbers: stars (nstars of them; 0: none)
    and the dust's thermal emission (cold: none), scattering isotropic,
    Henyey-Greenstein (2), tabulated (3, 4) and polarized (5), weighted
    photons on and off, the scattering-event and absorption limits."""
    from test_mono import mono_inputs

    mode = {"scattering_mode_max": keys.pop("scattering_mode_max", 1)}
    if model in OCTREES or model in SPHER:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso", **mode)
    else:
        d = prepare(model, tmp_path / model, **mode)
    if nstars == 0:
        (d / "stars.inp").unlink()
    elif nstars:
        write_stars(d, nstars)
    mono_inputs(d, **keys)
    xcheck(radmc3d, d, "mono", "meanint mismatches:            0")


def more_species(d, n=2):
    """The model in d with its one dust species n times (the k-th, k > 1,
    at 0.37 + 0.03 (k - 2) times the density); for n > 2 with opacities
    (dustkappa) of their own: absorption and scattering times 1 + 0.05 k
    and 1 - 0.03 k, g times 1 - 0.02 k (k from 1)."""
    op = (d / "dustopac.inp").read_text().splitlines()
    name, more = op[5].split()[0], []
    for k in range(1, n):
        src = d / f"dustkappa_{name}.inp"
        if n == 2 or not src.exists():
            more += op[3:7]
            continue
        t = [x for x in src.read_text().splitlines() if not x.startswith("#")]
        f = (1 + 0.05 * k, 1 - 0.03 * k, 1 - 0.02 * k)
        rows = [r.split() for r in t[2:] if r.strip()]
        rows = [
            [r[0]] + [repr(float(v) * f[i]) for i, v in enumerate(r[1:])]
            for r in rows
        ]
        (d / f"dustkappa_{name}{k}.inp").write_text(
            "\n".join([*t[:2], *(" ".join(r) for r in rows)]) + "\n"
        )
        more += [*op[3:5], f"{name}{k}", op[6]]
    (d / "dustopac.inp").write_text(
        "\n".join([*op[:1], str(n), *op[2:7], *more])
    )
    t = (d / "dust_density.inp").read_text().split()
    rho = t[3 : 3 + int(t[1])]
    more = [
        repr((0.34 + 0.03 * k) * float(r)) for k in range(1, n) for r in rho
    ]
    (d / "dust_density.inp").write_text(
        "\n".join([t[0], t[1], str(n), *rho, *more])
    )


@pytest.mark.parametrize(
    "model, mode, nstars, nspec",
    [
        ("run_simple_1", 1, None, 1),
        ("run_simple_2_scatiso", 1, 0, 1),
        ("run_simple_2_scatiso", 2, 3, 1),
        ("run_simple_2_scatmat", 3, None, 1),
        ("run_simple_1_twodustspec", 2, None, 2),
        ("run_spher2d_1", 1, None, 1),
        ("wedge", 3, None, 1),
        ("cart3d", 2, None, 1),
        ("run_simple_2_scatmat", 4, None, 1),
        ("run_simple_2_scatmat", 4, None, 2),
        ("run_simple_2_scatmat", 5, 3, 1),
        ("run_simple_2_scatmat", 5, None, 2),
        ("sphere", 5, None, 1),
        ("cart3d", 5, None, 1),
        ("run_simple_2_scatiso", 2, None, 20),
    ],
)
def test_scatsrc(model, mode, nstars, nspec, radmc3d, tmp_path):
    """The engine's scattering source for images (towards one direction)
    == do_monte_carlo_scattering with scatsrc, bitwise, on Fortran's random
    numbers; scattering_mode mode (4, 5: all Stokes components), nstars
    stars (0: none) or the model's, nspec species (the model's nspec times);
    the scattering events counted alike."""
    from test_mono import mono_inputs

    if model in OCTREES or model in SPHER:
        d = mc_grid(
            tmp_path / model,
            model,
            "run_simple_2_scatmat",
            scattering_mode_max=mode,
        )
    else:
        d = prepare(model, tmp_path / model, scattering_mode_max=mode)
    if nstars == 0:
        (d / "stars.inp").unlink()
    elif nstars:
        write_stars(d, nstars)
    if nspec > 1 and model != "run_simple_1_twodustspec":
        more_species(d, nspec)
    mono_inputs(d, nphot_scat=10_000)
    xcheck(radmc3d, d, "mono", "scatsrc mismatches:            0", "scatsrc")


@pytest.mark.parametrize("nphi, nspec", [(8, 1), (8, 2), (360, 1)])
def test_2daniso(nphi, nspec, radmc3d, tmp_path):
    """As test_scatsrc, on a 2-D spherical grid with scattering_mode 5, where
    the camera tallies for dust_2daniso_nphi + 1 azimuths: all of them
    bitwise (Fortran allows no mirror symmetry with polarization)."""
    grid = "disc2d"
    from test_mono import mono_inputs

    d = mc_grid(
        tmp_path / grid,
        grid,
        "run_simple_2_scatmat",
        scattering_mode_max=5,
        dust_2daniso_nphi=nphi,
    )
    if nspec == 2:
        more_species(d)
    mono_inputs(d, nphot_scat=3_000)
    out = xcheck(
        radmc3d, d, "mono", "scatsrc mismatches:            0", "scatsrc"
    )
    assert f"directions: {nphi + 1:12d}" in out


@pytest.mark.parametrize(
    "mode, what", [(1, "meanint"), (5, "meanint"), (5, "scatsrc")]
)
def test_aligned_emission(mode, what, radmc3d, tmp_path):
    """The engine's monochromatic Monte Carlo with the thermal emission of
    aligned grains (directions and, with scattering_mode 5, polarization)
    == Fortran's, bitwise: the mean intensity or the scattering source."""
    from test_mono import mono_inputs

    d = prepare(
        "run_simple_1_align",
        tmp_path / "align",
        alignment_mode=1,
        scattering_mode_max=mode,
    )
    n = int((d / "dust_density.inp").read_text().split()[1])
    (d / "dust_temperature.dat").write_text(f"1\n{n}\n1\n" + "50.\n" * n)
    mono_inputs(d, nphot_scat=5000)
    (d / "mcmono_wavelength_micron.inp").write_text("3\n10.\n100.\n850.\n")
    a = [what] if what == "scatsrc" else []
    xcheck(radmc3d, d, "mono", f"{what} mismatches:            0", *a)


@pytest.mark.parametrize(
    "model, nstars, keys",
    [
        ("run_simple_1", None, {}),
        ("run_simple_1", None, {"iranfreqmode": 0}),
        ("run_simple_1_twodustspec", None, {}),
        ("run_simple_1_twodustspec", None, {"itempdecoup": 0}),
        ("run_simple_1_twodustspec", 3, {"itempdecoup": 0, "iranfreqmode": 0}),
        ("run_simple_2_scatiso", None, {}),
        ("run_simple_2_scatiso", None, {"mc_weighted_photons": 0}),
        ("run_simple_2_scatiso", 3, {}),
        ("run_simple_2_scatiso", 2, {"mc_weighted_photons": 0}),
        ("run_spher1d_1", None, {}),
        ("run_spher2d_1", None, {}),
        ("run_spher2d_1_nomirror", 2, {}),
        ("run_ppdisk_simple_1", None, {}),
        ("cart3d", None, {}),
        ("spher2d", None, {}),
        ("spher3dm", None, {}),
        ("run_simple_2_scatiso", None, {"scattering_mode_max": 2}),
        ("run_simple_2_scatmat", None, {"scattering_mode_max": 3}),
        ("run_simple_2_scatmat", 3, {"scattering_mode_max": 4}),
        ("run_simple_1_twodustspec", None, {"scattering_mode_max": 2}),
        ("wedge", None, {"scattering_mode_max": 2}),
        ("sphere", None, {"scattering_mode_max": 2}),
        ("run_simple_2_scatmat", None, {"scattering_mode_max": 5}),
        ("run_simple_2_scatmat", 3, {"scattering_mode_max": 5, "nspec": 2}),
        ("sphere", None, {"scattering_mode_max": 5}),
        ("run_simple_2_scatiso", None, {"scattering_mode_max": 2, "nspec": 20}),
        ("run_simple_2_scatiso", None, {"itempdecoup": 0, "nspec": 20}),
    ],
)
def test_thermal(model, nstars, keys, radmc3d, tmp_path):
    """The engine's thermal Monte Carlo == do_monte_carlo_bjorkmanwood,
    bitwise, on Fortran's random numbers: absorbed energies, escaped
    photons per frequency and dust temperatures; nstars stars, isotropic
    scattering, weighted photons on and off, both iranfreqmodes, two
    species with their own (itempdecoup = 1) or a common temperature;
    scattering Henyey-Greenstein (2), tabulated (3, 4) and polarized (5),
    with nspec the species nspec times (more than 16 too);
    Cartesian and spherical grids (with and without a mirror), regular and
    oct-trees (OCTREES, SPHER, in AU)."""
    keys = {"nphot": 20_000, "scattering_mode_max": 1, **keys}
    nspec = keys.pop("nspec", 1)
    if model in OCTREES or model in SPHER:
        src = "run_simple_2_scat" + (
            "mat" if keys["scattering_mode_max"] > 2 else "iso"
        )
        d = mc_grid(tmp_path / model, model, src, **keys)
    else:
        d = prepare(model, tmp_path / model, **keys)
    if nstars:
        write_stars(d, nstars)
    if nspec > 1:
        more_species(d, nspec)
    out = xcheck(
        radmc3d,
        d,
        "thermal",
        "energy, spectrum, temperature mismatches:            0           0"
        "           0",
    )
    assert "stops:                     0" in out, out


@pytest.mark.parametrize(
    "model, f, nphot, keys",
    [
        ("run_ppdisk_simple_1", 1e3, 20_000, {}),
        ("run_spher2d_1", 1e3, 20_000, {}),
        ("run_simple_1", 1e2, 1000, {}),
        ("run_simple_1", 1e2, 300, {"scattering_mode_max": 2}),
        ("run_simple_1_twodustspec", 1e2, 500, {}),
        ("run_simple_1_twodustspec", 1e2, 500, {"itempdecoup": 0}),
        ("cart3d", 1e4, 1000, {}),
        ("spher3dm", 1e2, 300, {}),
        ("wedge", 1e3, 1000, {"scattering_mode_max": 2}),
        ("run_simple_2_scatmat", 1e4, 300, {"scattering_mode_max": 5}),
        ("wedge", 1e3, 1000, {"scattering_mode_max": 5}),
        ("run_simple_1", 1e2, 500, {"nspec": 20}),
    ],
)
def test_mrw(model, f, nphot, keys, radmc3d, tmp_path):
    """The engine's modified random walk == Fortran's, bitwise (as
    test_thermal), in models made optically thick (densities times f), the
    walk triggered after 10 events in a cell; Cartesian and spherical,
    regular and oct-trees, two species, Henyey-Greenstein scattering;
    polarized scattering, where the next scattering after a walk starts
    from the direction before it (photpkg keeps it); 20 species."""
    keys = {"nphot": nphot, "scattering_mode_max": 1, **keys}
    nspec = keys.pop("nspec", 1)
    keys |= {"modified_random_walk": 1, "mrw_count_trigger": 10}
    if model in OCTREES or model in SPHER:
        src = "mat" if keys["scattering_mode_max"] > 2 else "iso"
        d = mc_grid(tmp_path / model, model, f"run_simple_2_scat{src}", **keys)
    else:
        d = prepare(model, tmp_path / model, **keys)
    if nspec > 1:
        more_species(d, nspec)
    thicken(d, f)
    out = xcheck(
        radmc3d,
        d,
        "thermal",
        "energy, spectrum, temperature mismatches:            0           0"
        "           0",
    )
    assert "stops:                     0" in out, out
    assert re.search(r"used the random walk: +[1-9]", out), out


@pytest.mark.parametrize(
    "model, f, keys",
    [
        ("run_simple_1", 1, {}),
        ("sphere", 1, {"scattering_mode_max": 2}),
        ("cart3d", 1, {}),
        ("run_simple_1", 1e2, {"modified_random_walk": 1}),
    ],
)
def test_photon_statistics(model, f, keys, radmc3d, tmp_path):
    """With debug_write_stats, the engine's photons through each cell
    (mc_iphotcount) == walk_cells_thermal's, bitwise (as test_thermal);
    also with the modified random walk (densities times f)."""
    keys = {"nphot": 2000, "scattering_mode_max": 1, **keys}
    keys |= {"debug_write_stats": 1, "mrw_count_trigger": 10}
    if model in OCTREES or model in SPHER:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso", **keys)
    else:
        d = prepare(model, tmp_path / model, **keys)
    thicken(d, f)
    out = xcheck(radmc3d, d, "thermal", "photon count mismatches:            0")
    assert "stops:                     0" in out, out
    n = re.search(r"through the cells fortran: +(\S+)", out)
    assert float(n.group(1)) > keys["nphot"], out


SOURCE_FILES = {
    "ext": ["external_source.inp"],
    "heat": ["heatsource.inp"],
    "ssrc": ["stellarsrc_templates.inp", "stellarsrc_density.inp"],
}


@pytest.mark.parametrize("what", ["mono", "thermal"])
@pytest.mark.parametrize(
    "model, kinds, keys",
    [
        ("run_simple_1_thermbc", "", {}),
        ("run_simple_1_thermbc", "", {"mc_weighted_photons": 0}),
        ("run_simple_1", "ext", {}),
        ("run_simple_1", "heat", {}),
        ("run_simple_1_twodustspec", "heat", {}),
        ("run_simple_1", "ssrc", {}),
        ("run_simple_1", "ext heat ssrc bc", {}),
        ("run_simple_1", "ext heat ssrc bc", {"mc_weighted_photons": 0}),
        ("run_spher2d_1", "ext heat ssrc", {}),
        ("run_spher2d_1_nomirror", "ext ssrc", {}),
        ("cart3d", "ext heat ssrc bc", {}),
        ("spher3dm", "ext heat ssrc", {"scattering_mode_max": 2}),
        ("pp1d", "illum bc", {}),
        ("pp1d", "illum bc heat ssrc", {"mc_weighted_photons": 0}),
        ("pp1d", "heat", {}),
        ("pp2d", "bc heat ssrc", {}),
        ("pp2d", "bc", {"mc_weighted_photons": 0}),
    ],
)
def test_mc_sources(model, kinds, keys, what, radmc3d, tmp_path):
    """The engine's Monte Carlo with the other sources == Fortran's,
    bitwise (as test_mono and test_thermal): thermal boundaries (bc, or
    the model's own), the external field (ext), heat sources (heat, in the
    thermal Monte Carlo only; two species) and stellar sources (ssrc), one
    by one and
    together, weighted photons on and off; spherical grids with and
    without a mirror, oct-trees; stars as spheres in spherical grids
    (Fortran stops on them in Cartesian ones); plane-parallel grids, with
    illumination beams (illum) in 1-D, without stars (Fortran stops)."""
    from test_mono import mono_inputs

    keys = dict(keys)  # shared by both values of what
    mode = {"scattering_mode_max": keys.pop("scattering_mode_max", 1)}
    if what == "thermal":
        mode |= {"nphot": 20_000, **keys}
    if model in OCTREES or model in SPHER or model in PARALLEL:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso", **mode)
    else:
        d = prepare(model, tmp_path / model, **mode)
    spher = int((d / "amr_grid.inp").read_text().split()[2]) >= 100
    if kinds:  # Fortran stops on star spheres in Cartesian grids
        add_sources(d, thermbc="bc" in kinds, spheres=spher)
        for k, files in SOURCE_FILES.items():
            for f in files if k not in kinds else []:
                (d / f).unlink()
    if model in PARALLEL:  # no external field: its sphere would be 1e90
        (d / "external_source.inp").unlink(missing_ok=True)
        with open(d / "radmc3d.inp", "a") as f:
            f.write("thermal_boundary_yl = 60.\n" if model == "pp2d" else "")
    if "illum" in kinds:  # from above at 30 degrees, from below at 120
        add_illum(d, [(30, 0, 1e-9), (120, 40, 2e-9)])
    if what == "mono":
        mono_inputs(d, **keys)
        xcheck(radmc3d, d, "mono", "meanint mismatches:            0")
        return
    out = xcheck(
        radmc3d,
        d,
        "thermal",
        "energy, spectrum, temperature mismatches:            0           0"
        "           0",
    )
    assert "stops:                     0" in out, out


@pytest.mark.parametrize(
    "model, mode, sel, what",
    [
        ("run_simple_2_scatiso", 1, (1, 1), "meanint"),
        ("run_simple_2_scatiso", 1, (2, 1_000_000_000), "meanint"),
        ("run_simple_2_scatiso", 2, (2, 3), "meanint"),
        ("run_spher2d_1", 1, (2, 2), "meanint"),
        ("run_simple_2_scatiso", 1, (2, 2), "scatsrc"),
        ("run_simple_2_scatmat", 3, (1, 1), "scatsrc"),
        ("run_simple_2_scatmat", 4, (3, 1_000_000_000), "scatsrc"),
        ("run_simple_2_scatmat", 5, (2, 1_000_000_000), "scatsrc"),
    ],
)
def test_selectscat(model, mode, sel, what, radmc3d, tmp_path):
    """selectscat (the analysis mode): tallies only from scattering sel[0]
    to sel[1] (1: before the first), bitwise as test_mono and
    test_scatsrc; mean intensity and scattering source, scattering modes
    1-5, Cartesian and spherical."""
    from test_mono import mono_inputs

    if model in SPHER:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso")
    else:
        d = prepare(model, tmp_path / model, scattering_mode_max=mode)
    mono_inputs(
        d,
        nphot_scat=10_000,
        selectscat_iscat_first=sel[0],
        selectscat_iscat_last=sel[1],
    )
    a = [what] if what == "scatsrc" else []
    out = xcheck(radmc3d, d, "mono", f"{what} mismatches:            0", *a)
    assert float(re.search(r"sum fortran: +(\S+)", out)[1]) > 0, out


@pytest.mark.parametrize("scat", [False, True])
@pytest.mark.parametrize(
    "model",
    ["run_simple_1", "run_simple_1_twodustspec", "cart3d", "cart2d", "cart0"],
)
def test_formal(model, scat, radmc3d, tmp_path):
    """The engine's first-order formal solution == camera_serial_raytrace,
    bitwise: the intensity of rays from outside and along cell diagonals,
    at frequencies on, between and outside the grid, with a scattering
    source (all frequencies, and one as in mcscat_monochromatic) or none."""
    from test_mono import mono_inputs

    if model in OCTREES:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso")
    else:
        d = prepare(model, tmp_path / model)
    mono_inputs(d)
    a = ["scat"] if scat else []
    out = xcheck(radmc3d, d, "formal", "formal mismatches:            0", *a)
    assert int(re.search(r"through the grid: +(\d+)", out)[1]) > 1000, out


@pytest.mark.parametrize(
    "model, args",
    [
        ("run_simple_1", "stokes"),
        ("run_simple_1", "scat stokes"),
        ("cart3d", "scat stokes"),
        ("run_simple_1_align", "scat stokes align"),
    ],
)
def test_formal_stokes(model, args, radmc3d, tmp_path):
    """As test_formal with I, Q, U, V: a random polarized scattering source
    and initial intensity, and aligned grains (random directions, some
    along the rays, and efficiencies; at fixed temperatures)."""
    from test_image import align
    from test_mono import mono_inputs

    if model in OCTREES:
        d = mc_grid(tmp_path / model, model, "run_simple_2_scatiso")
    else:
        d = prepare(model, tmp_path / model)
    mono_inputs(d)
    if "align" in args:
        align(d)
    out = xcheck(
        radmc3d, d, "formal", "formal mismatches:            0", *args.split()
    )
    assert int(re.search(r"through the grid: +(\d+)", out)[1]) > 1000, out


def linelist(d):
    """A second species "xy" from a linelist (with its partition function
    table), CO's first 10 levels only, CO's partition function from a file
    and no microturbulence"""
    (d / "lines.inp").write_text("2\n2\nco leiden 0 10 0\nxy linelist 0 0 0\n")
    part = [
        f"{t:.6g} {1 + 0.37 * t:.6g}" for t in (2.0, 10.0, 50.0, 300.0, 3000.0)
    ]
    rows = [
        "1 1300.4095 7.2e-8 0.0 3.85 1.0 3.0",
        "2 1300.41 6.9e-7 3.85 11.5 3.0 5.0",
        "3 1300.4105 3.1e-7 11.5 20.0 5.0 7.0",
    ]
    (d / "linelist_xy.inp").write_text(
        "\n".join(
            [
                "comment",
                "comment",
                "1",
                "comment",
                "XY",
                "comment",
                "comment",
                "30.0",
            ]
            + ["comment", "1", "comment", "0", "comment", "5", "comment", *part]
            + ["comment", "3", "comment", *rows]
        )
        + "\n"
    )
    (d / "partitionfunction_co.inp").write_text(
        "1\n3\n5.0 2.2\n50.0 18.4\n500.0 181.0\n"
    )
    t = (d / "numberdens_co.inp").read_text().split("\n")
    vals = " ".join(t[2:]).split()
    (d / "numberdens_xy.inp").write_text(
        "\n".join(t[:2] + [f"{1e-3 * float(v):.6e}" for v in vals]) + "\n"
    )
    (d / "microturbulence.inp").unlink()


@pytest.mark.fortran
@pytest.mark.parametrize(
    "model,case",
    [
        ("run_lines_lte_3d_1", ""),
        ("run_ppdisk_simple_1_line", ""),
        ("run_lines_lte_3d_1", "linelist"),
        ("run_lines_lte_3d_1", "levelpop"),
    ],
)
def test_lines(model, case, radmc3d, tmp_path):
    """The engine's line data == Fortran's: molecular data, partition
    functions (computed from the levels, from a file or a linelist), level
    subsets and the cell fields, with LTE populations stored as for images
    or read from a file (lines_mode 50, written by calcpop writepop). The
    disc gets a gas temperature (it has none before mctherm)."""
    d = prepare(model, tmp_path / model, lines_mode=1)
    n = int((d / "numberdens_co.inp").read_text().split()[1])
    if model == "run_ppdisk_simple_1_line":
        t = "\n".join(f"{20 + 0.01 * i:g}" for i in range(n))
        (d / "gas_temperature.inp").write_text(f"1\n{n}\n{t}\n")
    if case == "linelist":
        linelist(d)
    a = []
    if case == "levelpop":
        run([radmc3d, "calcpop", "writepop"], d, check=True)
        a = ["50"]
    out = xcheck(radmc3d, d, "lines", "line mismatches:            0", *a)
    nspec = 2 if case == "linelist" else 1
    assert f"species:            {nspec}" in out, out


@pytest.mark.fortran
def test_voigt(radmc3d, tmp_path):
    """The engine's voigt_humlicek == Fortran's, bitwise, in all four of
    its regions and on their boundaries."""
    out = xcheck(radmc3d, tmp_path, "voigt", "voigt mismatches:")
    m = re.search(r"checked +(\d+) +voigt mismatches: +(\d+)", out)
    assert m and int(m[1]) > 20000 and int(m[2]) == 0, out
