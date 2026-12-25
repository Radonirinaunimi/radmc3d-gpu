"""Level populations on the engine == Fortran's (calcpop writepop)."""

import numpy as np
import pytest
from conftest import BACKEND, prepare, run
from test_xcheck import linelist


def gas_temperature(d, f):
    """gas_temperature.inp with f(i, t) for cell i (t: the old value, or
    20 K + 0.01 i if there is none)"""
    p = d / "gas_temperature.inp"
    n = int((d / "numberdens_co.inp").read_text().split()[1])
    old = p.read_text().split()[2:] if p.exists() else [20 + 0.01 * i for i in range(n)]
    t = "\n".join(f"{f(i, float(v)):.9g}" for i, v in enumerate(old))
    p.write_text(f"1\n{n}\n{t}\n")


def shifted_levels(d, shift=7.5):
    """CO with its levels shifted up by shift cm^-1 (the ground state not
    at 0), and of its levels only 1, 2, 4 and 5 stored (lines 2-1, 5-4)"""
    t = (d / "molecule_co.inp").read_text().split("\n")
    i = next(k for k, x in enumerate(t) if x.upper().startswith("!NUMBER OF ENERGY"))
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
            (d / "dust_temperature.dat").write_text(f"1\n{n}\n1\n" + "30.\n" * n)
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
        text[be] = [x for x in r.stdout.splitlines() if "WARNING" in x or "ERROR" in x]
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
