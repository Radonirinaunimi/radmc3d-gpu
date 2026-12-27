"""Images and spectra on the engine == Fortran's, byte for byte (the tests
build without FMA; on a GPU to 1e-12: its exp rounds differently), with
Fortran's sub-pixels, counters and warnings."""

import conftest
import numpy as np
import pytest
from conftest import prepare, run, userdef_build
from test_mono import mono_inputs
from test_xcheck import mc_grid

pytestmark = pytest.mark.fortran

# Aligned grains at fixed temperatures, without scattering photons
ALIGN = {"align": 1, "inp": {"nphot_scat": 0}}

# Pixels coarser than the cells are all sub-pixeled by Fortran, so most
# cases trace one ray per pixel (nofluxcons) or have pixels finer than the
# cells (npix 100 over 10 AU)
IMAGE = "image lambda 1000 incl 60 phi 30 npix 40"
ONE = " nofluxcons"
LOCOBS = (
    "image lambda 1000 locobsau 5 -3 40 pointau 0 0 0 npix 20 sizeradian 0.6"
)
SO = " secondorder"
# stars as spheres: a 1 R_sun star, imaged around it
SPH = {"inp": {"istar_sphere": 1}}
STAR = "image lambda 10 incl 60 npix 20"
OFF = " pointau 0.0313 0.0171 0"
CASES = [
    ("run_simple_1", IMAGE, {}),
    ("run_simple_1", IMAGE + ONE, {}),
    # several levels of sub-pixels; too few allowed (a warning)
    ("run_simple_1", "image lambda 1000 incl 60 phi 30 npix 4", {}),
    ("run_simple_1", "image lambda 1000 incl 60 phi 30 npix 8 nrrefine 1", {}),
    ("run_simple_1", "image lambda 1000 incl 60 npix 100 sizeau 10", {}),
    ("run_simple_1", "image lambda 10 incl 130 phi 250 posang 35" + ONE, {}),
    (
        "run_simple_1",
        "image lambda 1000 incl 20 zoomau -5 10 -3 7 npixx 30 npixy 20" + ONE,
        {},
    ),
    ("run_simple_1", "image lambda 1000 incl 40 pointau 3 -2 1" + ONE, {}),
    ("run_simple_1", "image lambdarange 5 2000 nlam 4 incl 70" + ONE, {}),
    # on a GPU a warp per ray (>= 16 frequencies, few pixels), > 32: lanes
    # take several
    ("run_simple_1", "image lambdarange 5 2000 nlam 40 incl 70" + ONE, {}),
    ("run_simple_1", IMAGE + " nostar", {}),
    ("run_simple_1", "sed incl 45 phi 10", {}),
    ("run_simple_1", IMAGE + ONE, {"external": True}),
    ("run_simple_1_twodustspec", "image lambda 100 incl 50" + ONE, {}),
    ("cart3d", "image lambda 10 incl 50 phi 20 npix 32 sizeau 3", {}),
    ("cart3d", "image lambda 10 incl 50 phi 20 npix 32 sizeau 3" + ONE, {}),
    ("cart0", "image lambda 10 incl 35 phi 60 npix 32 sizeau 2" + ONE, {}),
    # spherical: the inner cavity, the mirror, 1-D, oct-trees
    ("run_spher2d_1", "image lambda 100 incl 60 npix 30", {}),
    ("run_spher2d_1", "image lambda 10 incl 85 phi 40 npix 20" + ONE, {}),
    ("run_spher2d_1_nomirror", "image lambda 100 incl 120 npix 30", {}),
    # the limits of Fortran's cell size estimate, binding
    (
        "run_spher2d_1",
        "image lambda 100 incl 60 npix 30",
        {
            "inp": {
                "camera_min_drr": 0.5,
                "camera_min_dangle": 0.2,
                "camera_max_dangle": 0.25,
                "camera_spher_cavity_relres": 0.3,
            }
        },
    ),
    ("run_spher1d_1", "image lambda 100 npix 25", {}),
    # (its dust scatters: the engine's scattering Monte Carlo is Fortran's
    # only statistically)
    (
        "run_ppdisk_simple_1",
        "image lambda 1000 incl 50 phi 20 npix 30",
        {"inp": {"scattering_mode_max": 0}},
    ),
    ("spher3d", "image lambda 10 incl 50 phi 20 npix 24 sizeau 30", {}),
    ("spher3dx", "image lambda 10 incl 110 phi 70 npix 24 sizeau 30", {}),
    ("spher3dm", "image lambda 10 incl 30 phi 200 npix 24 sizeau 30", {}),
    ("sphere", "image lambda 10 incl 70 phi 10 npix 24 sizeau 30", {}),
    ("cap", "image lambda 10 incl 20 phi 100 npix 24 sizeau 30" + ONE, {}),
    # circular images and spectra (spherical grids only); an aperture
    ("run_spher2d_1", "image circ lambda 100 incl 60", {}),
    ("run_spher2d_1", "image circ lambdarange 5 2000 nlam 40 incl 70", {}),
    ("run_spher2d_1", "image circ lambda 10 incl 30", {"external": True}),
    ("run_spher1d_1", "image circ lambda 100 nostar", {}),
    ("spher3dx", "image circ lambda 10 incl 110 phi 70", {}),
    ("run_spher2d_1", "sed circ incl 45", {}),
    ("run_simple_1", "sed incl 45 phi 10 useapert dpc 1", {"aperture": True}),
    # trace modes: the optical depth and the dust column (Fortran puts it
    # at the first wavelength only), with sub-pixels; tracenormal undoes
    ("run_simple_1", "image lambda 10 incl 60 phi 30 npix 20 tracetau", {}),
    ("run_simple_1", "image lambdarange 5 2000 nlam 40 tracetau" + ONE, {}),
    ("run_simple_1", "image lambdarange 5 2000 nlam 4 tracecolumn", {}),
    ("run_simple_1", "image lambda 10 incl 60 tracetau tracenormal", {}),
    ("run_simple_1_twodustspec", "image lambda 100 tracecolumn" + ONE, {}),
    ("cart3d", "image lambda 10 incl 50 npix 32 sizeau 3 tracetau", {}),
    ("run_spher2d_1", "image lambda 100 incl 60 npix 30 tracetau", {}),
    ("run_spher2d_1", "image circ lambda 100 incl 60 tracecolumn", {}),
    # with scattering: only the extinction counts, so the same bytes
    ("run_ppdisk_simple_1", "image lambda 1000 incl 50 npix 30 tracetau", {}),
    # the tau surface (image.out and tausurface_3d.out): rays that do not
    # reach it; posang, pointing, wavelengths; spherical, an oct-tree; the
    # warning for an optical depth beyond 1e14 tausurface
    ("run_simple_1", "tausurf 1 lambda 10 incl 60 phi 30 npix 30", {}),
    (
        "run_simple_1",
        "tausurf 3 lambdarange 5 2000 nlam 40 incl 70 posang 20 pointau 3 -2 1",
        {},
    ),
    ("run_simple_1", "tausurf 1e-13 lambda 10 npix 10", {}),
    # where tau - tausurface rounds to tau, Fortran's interpolation leaves
    # the step and it stops
    ("run_simple_1", "tausurf 1e-20 lambda 10 npix 10", {"stops": "STOP 9223"}),
    ("cart3d", "tausurf 0.5 lambda 10 incl 50 phi 20 npix 32 sizeau 3", {}),
    ("run_spher2d_1", "tausurf 1 lambda 100 incl 60 npix 30", {}),
    ("spher3dx", "tausurf 1 lambda 10 incl 110 phi 70 npix 24 sizeau 30", {}),
    # camera options; a local observer (angles; Fortran: nofluxcons only)
    ("run_spher2d_1", "image lambda 100 incl 60 npix 30 sloppy", {}),
    (
        "run_simple_1",
        "image lambda 1000 incl 20 zoomau -5 10 -3 6 npixx 30 npixy 25 truepix",
        {"stops": "Non-square pixels not allowed"},
    ),
    ("run_simple_1", "image lambda 1000 incl 40 pointpc 2e-5 0 0" + ONE, {}),
    ("run_simple_1", LOCOBS + ONE, {}),
    (
        "run_simple_1",
        LOCOBS.replace("image lambda 1000", "tausurf 1 lambda 10") + ONE,
        {},
    ),
    ("run_simple_1", LOCOBS + " projection 2 zenith 20 posang 30" + ONE, {}),
    (
        "run_spher2d_1",
        "image lambda 100 locobsau 30 20 10 npix 20 sizeradian 2" + ONE,
        {},
    ),
    (
        "run_spher2d_1",
        "image lambda 10 locobsau 0 300 300 pointau 0 0 0 npix 24 "
        "sizeradian 1 projection 2" + ONE,
        {},
    ),
    # the observer inside a Cartesian grid
    (
        "run_simple_1",
        "image lambda 1000 locobsau 1 2 3 npix 20 sizeradian 2" + ONE,
        {},
    ),
    # truezoom; rays entering on grid lines (x = 0, y = 0); a 2-D oct-tree
    # entered through the upper face of its inactive dimension (and freed:
    # on Linux that crashed)
    (
        "run_simple_1",
        "image lambda 1000 incl 20 zoomau -5 10 -3 6 npixx 30 npixy 18 "
        "truezoom",
        {},
    ),
    ("run_simple_1", "image lambda 1000 incl 0 npix 31" + ONE, {}),
    # pixel centres on the walls, the outer ones on the grid's edge
    (
        "run_simple_1",
        "image lambda 1000 incl 0 npix 33 sizeau 33" + ONE,
        {"au_walls": True},
    ),
    ("cart2d", "image lambda 10 incl 150 phi 20 npix 32 sizeau 3" + ONE, {}),
    # free-free (gas inputs from the dust density): with dust, alone, at
    # several wavelengths, the optical depth, spherical; the switches
    ("run_simple_1", "image lambda 1e4 incl 60 npix 20", {"ff": 1}),
    ("run_simple_1", "image lambda 1e4 incl 60 npix 20 nodust", {"ff": 1}),
    ("run_simple_1", "image lambdarange 10 1e5 nlam 40" + ONE, {"ff": 1}),
    ("run_simple_1", "image lambda 3e4 npix 20 tracetau", {"ff": 1}),
    ("run_spher2d_1", "image lambda 1e4 incl 60 npix 30", {"ff": 1}),
    ("run_spher2d_1", "image circ lambda 1e4 incl 60 nodust", {"ff": 1}),
    ("run_simple_1", "image lambda 1e4 npix 20 inclgascont", {"ff": 0}),
    ("run_simple_1", "image lambda 1e4 npix 20 inclfreefree", {"ff": 0}),
    ("run_simple_1", "image lambda 1e4 npix 20 nogascont", {"ff": 1}),
    ("run_simple_1", "image lambda 1e4 npix 20 nofreefree", {"ff": 1}),
    ("run_simple_1", "image lambda 1e4 npix 20 nodust", {}),
    # noscat: no scattering Monte Carlo, so the same bytes
    ("run_ppdisk_simple_1", "image lambda 1000 incl 50 npix 30 noscat", {}),
    # stellar sources (Fortran's src and alp per cell): optical and
    # infrared, wavelengths, the optical depth, the tau surface, spherical
    ("run_simple_1", "image lambda 0.5 incl 60 npix 20", {"stellarsrc": 1}),
    (
        "run_simple_1",
        "image lambdarange 0.3 30 nlam 40" + ONE,
        {"stellarsrc": 1},
    ),
    ("run_simple_1", "image lambda 10 npix 20 tracetau", {"stellarsrc": 1}),
    ("run_simple_1", "tausurf 1 lambda 10 npix 20", {"stellarsrc": 1}),
    ("run_spher2d_1", "image lambda 1 incl 60 npix 30", {"stellarsrc": 1}),
    ("run_spher2d_1", "image circ lambda 1 incl 60", {"stellarsrc": 1}),
    # Stokes vectors (Q, U, V of Fortran's sources: without scattering 0),
    # with sub-pixels, an external source, the optical depth, circular
    # images, spectra, stellar sources
    ("run_simple_1", IMAGE + " stokes", {}),
    ("run_simple_1", "image lambda 1000 incl 60 phi 30 npix 4 stokes", {}),
    ("run_simple_1", IMAGE + ONE + " stokes", {"external": True}),
    ("run_simple_1", "image lambda 10 npix 20 tracetau stokes", {}),
    ("run_spher2d_1", "image circ lambda 100 incl 60 stokes", {}),
    ("run_simple_1", "sed incl 45 phi 10 stokes", {}),
    (
        "run_simple_1",
        "image lambda 0.5 incl 60 npix 20 stokes",
        {"stellarsrc": 1},
    ),
    # aligned grains (no scattering photons, so the same bytes): along the
    # field, across it (face-on: cos = 0 everywhere), posang, wavelengths
    # and sub-pixels; Fortran stops on other trace modes
    ("run_simple_1_align", "image lambda 400 incl 45 phi 45 npix 20", ALIGN),
    ("run_simple_1_align", "image lambda 400 npix 20", ALIGN),
    ("run_simple_1_align", "image lambda 400 incl 90 posang 30 npix 20", ALIGN),
    (
        "run_simple_1_align",
        "image lambdarange 100 1000 nlam 4 incl 60 npix 4",
        ALIGN,
    ),
    (
        "run_simple_1_align",
        "image lambda 400 incl 45 npix 20 tracetau",
        {**ALIGN, "stops": "camera_tracemode than 1"},
    ),
    # second order (Fortran's values at the cell corners): sub-pixels,
    # wavelengths, an external source, Stokes vectors, the optical depth and
    # the tau surface, oct-trees, spherical grids (camera_maxdphi's limit;
    # 0: none), circular images, spectra, free-free, stellar sources, jnu
    # or snu interpolated
    ("run_simple_1", IMAGE + SO, {}),
    ("run_simple_1", "image lambda 1000 incl 60 phi 30 npix 4" + SO, {}),
    ("run_simple_1", "image lambdarange 5 2000 nlam 4 incl 70" + ONE + SO, {}),
    ("run_simple_1", IMAGE + ONE + SO, {"external": True}),
    ("run_simple_1", IMAGE + " stokes" + SO, {}),
    (
        "run_simple_1",
        "image lambda 10 incl 60 phi 30 npix 20 tracetau" + SO,
        {},
    ),
    ("run_simple_1", "tausurf 1 lambda 10 incl 60 phi 30 npix 30" + SO, {}),
    ("cart3d", "image lambda 10 incl 50 phi 20 npix 32 sizeau 3" + SO, {}),
    ("cart2d", "image lambda 10 incl 50 phi 20 npix 32 sizeau 3" + SO, {}),
    ("cart0", "image lambda 10 incl 35 phi 60 npix 32 sizeau 2" + ONE + SO, {}),
    ("run_spher2d_1", "image lambda 100 incl 60 npix 30" + SO, {}),
    (
        "run_spher2d_1",
        "image lambda 100 incl 60 npix 30" + SO,
        {"inp": {"camera_maxdphi": 0}},
    ),
    ("run_spher2d_1_nomirror", "image lambda 100 incl 120 npix 30" + SO, {}),
    ("run_spher1d_1", "image lambda 100 npix 25" + SO, {}),
    ("spher3d", "image lambda 10 incl 50 phi 20 npix 24 sizeau 30" + SO, {}),
    ("sphere", "image lambda 10 incl 70 phi 10 npix 24 sizeau 30" + SO, {}),
    ("run_spher2d_1", "image circ lambda 100 incl 60" + SO, {}),
    ("run_simple_1", "sed incl 45 phi 10" + SO, {}),
    ("run_simple_1", "image lambda 1e4 incl 60 npix 20" + SO, {"ff": 1}),
    (
        "run_simple_1",
        "image lambda 0.5 incl 60 npix 20" + SO,
        {"stellarsrc": 1},
    ),
    ("run_simple_1", IMAGE + SO, {"inp": {"camera_interpol_jnu": 0}}),
    # stars as spheres (in the cavity of a spherical grid): resolved, off
    # the pointing position (with a position angle), as a point source
    # (nofluxcons; on a pixel edge; nrrefine 0: in the star's sub-pixels),
    # two stars in one pixel (face-on: all the way down), Stokes vectors,
    # wavelengths,
    # tracetau, the tau surface, circular images, spectra, without the
    # stars, second order; Cartesian: outside the grid, behind it and in
    # front of it
    ("run_spher2d_1", STAR + " sizeau 0.1", SPH),
    ("run_spher2d_1", STAR + " sizeau 1" + OFF + " posang 30", SPH),
    ("run_spher2d_1", STAR + " sizeau 10" + OFF + ONE, SPH),
    ("run_spher2d_1", STAR + " sizeau 10 pointau 0 0.0171 0" + ONE, SPH),
    ("run_spher2d_1", STAR + " sizeau 10" + OFF + " nrrefine 0", SPH),
    ("run_spher2d_1_nomirror", STAR + " sizeau 1", {**SPH, "stars": "two"}),
    ("run_spher2d_1_nomirror", STAR + " sizeau 0.1", {**SPH, "stars": "two"}),
    (
        "run_spher2d_1_nomirror",
        "image lambda 10 incl 0 npix 20 sizeau 0.1",
        {**SPH, "stars": "two"},
    ),
    ("run_spher2d_1", STAR + " sizeau 0.1" + OFF + " stokes", SPH),
    (
        "run_spher2d_1",
        "image lambdarange 1 20 nlam 4 incl 60 npix 10 sizeau 1",
        SPH,
    ),
    ("run_spher2d_1", STAR + " sizeau 0.1 tracetau", SPH),
    ("run_spher2d_1", "tausurf 1 lambda 10 incl 60 npix 20 sizeau 0.1", SPH),
    ("run_spher2d_1", "image circ lambda 10 incl 60", SPH),
    ("run_spher2d_1", "sed incl 60", SPH),
    ("run_spher2d_1", STAR + " sizeau 0.1 nostar", SPH),
    ("run_spher2d_1", STAR + " sizeau 0.1 secondorder", SPH),
    (
        "run_simple_1",
        "image lambda 10 npix 20 sizeau 30",
        {**SPH, "stars": "behind"},
    ),
    (
        "run_simple_1",
        "image lambda 10 npix 20 sizeau 30",
        {**SPH, "stars": "front"},
    ),
    # traced in Fortran
    (
        "run_simple_1",
        "image lambda 1000 incl 60 npix 8 diag_subpix",
        {"fortran": "diag_subpix"},
    ),
    (
        "run_simple_1",
        "image lambdarange 5 2000 nlam 4 tracecolumn" + SO,
        {"fortran": "second-order tracecolumn"},
    ),
]


def aperture(d):
    """An aperture_info.inp: radius 3 to 8 arcsec over the wavelengths."""
    (d / "aperture_info.inp").write_text("1\n2\n0.01 3.0\n1e5 8.0\n")


def au_walls(d):
    """The model's cells between walls at whole AU (as sizeau counts
    them), so that pixel centres can lie exactly on walls."""
    t = (d / "amr_grid.inp").read_text().split("\n")
    n = [int(v) for v in t[5].split()]
    walls = [repr((i - k // 2) * 1.496e13) for k in n for i in range(k + 1)]
    (d / "amr_grid.inp").write_text("\n".join(t[:6] + walls) + "\n")


def ff(d, on):
    """Free-free inputs: electron and ion densities 1e24 rho + 1e3 per
    cm^3, the gas between 6000 and 12000 K with rho; incl_freefree if on
    (else the command line switches it on)."""
    t = (d / "dust_density.inp").read_text().split()
    n = int(t[1])
    rho = np.array(t[3 : 3 + n], float)
    ne = 1e24 * rho + 1e3
    tg = 6000 + 6000 * rho / rho.max()
    for f, v in (("electron", ne), ("ion", ne), ("gas_temperature", tg)):
        name = f + ("_numdens.inp" if f != "gas_temperature" else ".inp")
        (d / name).write_text(
            "1\n%d\n" % n + "\n".join("%.17e" % x for x in v) + "\n"
        )
    if on:
        with open(d / "radmc3d.inp", "a") as fh:
            fh.write("incl_freefree = 1\n")


def stellarsrc(d):
    """Stellar sources: one template, an 8000 K blackbody of 1 R_sun and
    1 M_sun, at 1e3 times the dust density."""
    lam = (d / "wavelength_micron.inp").read_text().split()
    t = (d / "dust_density.inp").read_text().split()
    n = int(t[1])
    rho = 1e3 * np.array(t[3 : 3 + n], float)
    tpl = ["2", "1", lam[0], *lam[1 : 1 + int(lam[0])], "-8000", "6.96e10"]
    (d / "stellarsrc_templates.inp").write_text("\n".join([*tpl, "1.99e33\n"]))
    v = "\n".join("%.17e" % x for x in rho)
    (d / "stellarsrc_density.inp").write_text(f"1\n{n}\n1\n{v}\n")


def align(d):
    """Dust temperatures of 30 to 50 K (no mctherm)."""
    n = int((d / "dust_density.inp").read_text().split()[1])
    t = "\n".join(str(30 + 20 * (i % 7) / 6) for i in range(n))
    (d / "dust_temperature.dat").write_text(f"1\n{n}\n1\n{t}\n")


def stars(d, kind):
    """stars.inp (format 2): "two", a smaller, cooler star 0.012 au above
    the example's, listed first (axial symmetry: on the z axis, no mirror);
    or the star, 1 au in radius, moved out of the Cartesian grid to
    z = -15 au ("behind" a face-on image) or +15 au ("front")"""
    t = (d / "stars.inp").read_text().split("\n")
    nlam = int(t[1].split()[1])
    lam, spec, star = t[5 : 5 + nlam], [t[6 + nlam]], [t[3]]
    if kind == "two":
        star, spec = (
            [" 3.48e10 1.0e33 0.0 0.0 1.8e11", *star],
            ["-4.0e3", *spec],
        )
    else:
        x = t[3].split()
        x[0], x[4] = (
            "1.5e13",
            "%g" % ((-15 if kind == "behind" else 15) * 1.496e13),
        )
        star = [" ".join(x)]
    head = ["2", f"{len(star)} {nlam}", ""]
    (d / "stars.inp").write_text(
        "\n".join([*head, *star, "", *lam, "", *spec]) + "\n"
    )


def external(d):
    """An external_source.inp: a flat 1e-20 on the model's wavelengths."""
    lam = (d / "wavelength_micron.inp").read_text().split()
    (d / "external_source.inp").write_text(
        "\n".join(["2", lam[0], *lam[1:], *["1e-20"] * int(lam[0])]) + "\n"
    )


@pytest.mark.parametrize("model, command, keys", CASES)
def test_image(model, command, keys, radmc3d, tmp_path):
    """camera_make_rect_image on the engine (the backend of the run; cpu in
    a fortran run): image.out (spectrum.out) the same bytes as Fortran's,
    at sub-pixeled and plain pixels, point stars, posang, zoom, pointing,
    several wavelengths, two species, oct-trees, spherical grids, an
    external source, circular images and spectra, an aperture, the trace
    modes and the tau surface (and tausurface_3d.out), free-free and the
    dust, scattering and gas switches, stellar sources, Stokes vectors and
    aligned grains; and
    where the engine hands over, with a note."""
    compare(radmc3d, model, command, keys, tmp_path)


# A userdef_srcalp that replaces src and alp, per cell and frequency, and
# sets Q and U (Stokes vectors)
SRCALP = """subroutine userdef_srcalp(index,nrfreq,inu0,inu1,freq,src,alp)
  implicit none
  integer :: index,nrfreq,inu0,inu1,inu
  double precision :: freq(1:nrfreq),src(1:nrfreq,1:4),alp(1:nrfreq)
  if(index.lt.1) return
  do inu=inu0,inu1
     src(inu,1) = 0.5d0*src(inu,1) + 1d-35*mod(index,7)*freq(inu)/1d12
     alp(inu)   = 0.9d0*alp(inu) + 1d-17*mod(index,5)
     src(inu,2) = 0.3d0*src(inu,1)*(mod(index,3)-1)
     src(inu,3) = -0.2d0*src(inu,1)
  enddo
end subroutine userdef_srcalp"""


@pytest.mark.userdef
def test_userdef_srcalp(tmp_path):
    """userdef_srcalp (Fortran's src and alp per cell, with the hook): the
    same bytes as Fortran's, also with the optical depth, the tau surface,
    2500 wavelengths (two chunks of the per-cell tables) and Stokes
    vectors, of first and second order, also through a star as a sphere."""
    m = (conftest.ROOT / "src" / "userdef_module.f90").read_text()
    i = m.index("subroutine userdef_srcalp(")
    j = m.index("end subroutine userdef_srcalp") + len(
        "end subroutine userdef_srcalp"
    )
    (tmp_path / "userdef_module.f90").write_text(m[:i] + SRCALP + m[j:])
    radmc3d = userdef_build(tmp_path / "userdef_module.f90", tmp_path / "build")
    inp = {"inp": {"incl_userdef_srcalp": 1}}
    for k, cmd in enumerate(
        [
            "image lambda 10 incl 60 npix 20",
            "image lambda 10 npix 20 tracetau",
            "tausurf 1 lambda 10 npix 20",
            "image lambdarange 1 1000 nlam 2500 npix 4" + ONE,
            "image lambda 10 incl 60 posang 20 npix 20 stokes",
            "image lambda 10 incl 60 posang 20 npix 20 stokes" + SO,
        ]
    ):
        compare(radmc3d, "run_simple_1", cmd, inp, tmp_path / str(k))
    # a star as a sphere between polarized cells: its light, Q, U, V 0
    keys = {"inp": {**inp["inp"], **SPH["inp"]}}
    compare(
        radmc3d,
        "run_spher2d_1",
        STAR + " sizeau 0.1 stokes",
        keys,
        tmp_path / "s",
    )


def compare(radmc3d, model, command, keys, tmp_path):
    """Run command with Fortran and with the engine, compare the outputs"""
    engine = "cpu" if conftest.BACKEND == "fortran" else conftest.BACKEND
    out, text = {}, {}
    for be in ("fortran", engine):
        d = tmp_path / be
        if callable(model):  # it writes the model
            model(d, compute_backend=be, **keys.get("inp", {}))
        elif not model.startswith("run_"):
            mc_grid(
                d,
                model,
                "run_simple_2_scatiso",
                scattering_mode_max=0,
                compute_backend=be,
            )
        else:
            prepare(model, d, compute_backend=be, **keys.get("inp", {}))
        mono_inputs(d)
        for k in ("external", "aperture", "au_walls", "stellarsrc", "align"):
            if keys.get(k):
                globals()[k](d)
        if "stars" in keys:
            stars(d, keys["stars"])
        if "ff" in keys:
            ff(d, keys["ff"])
        if "setup" in keys:
            keys["setup"](d)
        r = run([radmc3d, *command.split(), "setthreads", "4"], d)
        if "stops" in keys:
            assert keys["stops"] in r.stderr + r.stdout
            continue
        assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
        f = ["spectrum.out" if command.startswith("sed") else "image.out"]
        if command.startswith("image circ"):
            f = ["circimage.out"]
        if command.startswith("tausurf"):
            f += ["tausurface_3d.out"]
        out[be] = b"".join((d / x).read_bytes() for x in f)
        text[be] = r.stdout

    if "stops" in keys:
        return

    # sub-pixeling diagnostics and resolution warnings, as Fortran's
    def diag(t):
        keep = ("(sub)pixels", "raytracing cost", "WARNING")
        return [x for x in t.splitlines() if any(k in x for k in keep)]

    assert diag(text[engine]) == diag(text["fortran"])
    if "warns" in keys:
        assert keys["warns"] in text["fortran"]
    note = "the image is traced in Fortran"
    if "fortran" in keys:
        assert f"{keys['fortran']}; {note}" in text[engine]
    else:
        assert note not in text[engine], text[engine][-2000:]
    if engine != "cuda":
        assert out["fortran"] == out[engine]
    else:
        a, b = (np.array(out[k].split(), float) for k in ("fortran", engine))
        # Q and U cancel to ~1e-9 of I in places, where exp's rounding
        # grows: there 1e-12 of the image's largest intensity (all < 1);
        # (keys "cuda_floor": a case's own, see where it is set)
        floor = keys.get("cuda_floor", 1e-12) * np.abs(a[np.abs(a) < 1]).max(
            initial=0
        )
        np.testing.assert_allclose(b, a, rtol=1e-12, atol=floor)
