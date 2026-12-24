"""Compare a Monte Carlo result with an ensemble of runs with other seeds."""

import numpy as np

# Calibrated with 1e5 photons and K = 8 on run_simple_1, run_spher2d_1,
# run_ppdisk_simple_1 and run_simple_1_twodustspec. Same code: chi2 <= 1.95,
# |bias| <= 0.52 (correlated cells in the optically thick disk); T * 1.03:
# |bias| >= 1.07 (run_simple_1, chi2 there only 2.2). So the bias does the
# detecting; chi2 catches errors in the per-cell scatter.
CHI2_MAX, BIAS_MAX = 2.5, 0.8


def read_dust_temperature(path):
    """All values of a formatted dust_temperature.dat, as one array."""
    return np.array(path.read_text().split()[3:], float)


def read_mean_intensity(path):
    """All values of a formatted mean_intensity.out, as one array."""
    t = path.read_text().split()
    return np.array(t[3 + int(t[2]) :], float)


def agree(x, runs, chi2_max=CHI2_MAX, bias_max=BIAS_MAX):
    """Is x statistically one more member of runs (one seed per row)?

    z is the deviation of x from the ensemble mean per cell, in units of
    the scatter expected for one more run. With the scatter estimated from
    K runs, z follows Student's t with K - 1 degrees of freedom: chi2 is
    mean(z**2) scaled so that it is 1 on average, bias = mean(z) catches
    small shifts of the whole field. Cells without scatter are skipped.
    """
    k = len(runs)
    mean, std = runs.mean(0), runs.std(0, ddof=1)
    cells = std > 0
    z = (x[cells] - mean[cells]) / (std[cells] * np.sqrt(1 + 1 / k))
    chi2 = np.mean(z**2) * (k - 3) / (k - 1)
    bias = np.mean(z)
    return chi2 < chi2_max and abs(bias) < bias_max, chi2, bias
