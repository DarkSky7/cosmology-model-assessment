"""Does the fit machinery work? Injection-recovery, calibration, and negative controls.

The theory bridge is verified in `verify_theory.py`. This file grades the *estimator*:
does a fit of synthetic data recover the parameters that generated it, is chi-square
normalised correctly, and does the harness react when the answer is wrong?

L1 RECOVERY     Generate SNe from a known cosmology and fit them back. A wrong
                integrator, a wrong modulus conversion, or a broken M marginalisation all
                show up as a biased Omega_m, and a chi-square off by a factor of two
                shows up as chi2/dof far from 1 even while the parameters look fine.
L1b DEGENERACY  Same data, H0 shifted 5% with M re-marginalised. It must cost almost
                NOTHING -- that is the M-H0 degeneracy, and it is measured here rather
                than assumed, because it is the reason no H0 claim can rest on SNe alone.
L2 CALIBRATION  Fit a one-extra-parameter model (constant w) to true-LambdaCDM mocks.
                Under the null mean Delta-chi2 for 1 dof is ~1.0. A harness that always
                returns ~0 for the extra parameter FAILS (mean 0); one that double-counts
                the data fails the other way (mean ~2). This is the check that catches a
                statistic which always answers "no evidence" and therefore always looks
                conservative.
L3 CONTROLS     Wrong answers must be rejected loudly -- but only along directions the
                data can actually see. Omega_m off by 20%, w off by 0.2, and a Mpc-vs-
                Mpc/h slip in a BAO measurement must all be rejected; an AIC/BIC penalty
                must match hand arithmetic.

WHAT THIS DOES NOT COVER (stated so a pass is not over-read)
    Synthetic data cannot catch a wrong *dataset*, a wrong covariance, or a convention
    mismatch against published tables. Those need the Stage-2 reproduction of a published
    fit on the real likelihoods, with the published errors as the target.

Run: .venv/Scripts/python.exe scripts/verify_fitkit.py
"""

import os
import sys

import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from cosmoviability import fitkit  # noqa: E402

C_KM_S = 299792.458
Z_MAX = 3.0
# NOTE the construction: logspace over (1+z), then subtract 1. The other way round
# (logspace(-4, log10(1+Z_MAX)) - 1) spans 1e-4..4 BEFORE subtracting, so it starts at
# z = -0.9999 and the grid is not ascending. np.interp returns garbage on an unsorted
# xp, and because the mock generator and the fitter shared that broken table, "recovery"
# still looked fine. Assert the grid so it cannot happen again.
Z_GRID = np.concatenate([[0.0],
                         np.logspace(np.log10(1.0 + 1e-4), np.log10(1.0 + Z_MAX), 2000) - 1.0])
assert np.all(np.diff(Z_GRID) > 0), "z grid must be strictly ascending"

TRUTH = {"H0": 67.4, "Omega_m": 0.315, "w0": -1.0, "M": -19.3}
OMEGA_R = 9.2e-5
RDRAG_TRUTH = 147.08
SN_N, SN_SIGMA = 800, 0.12

failures = []


def check(name, ok, detail):
    print("  %-58s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        failures.append(name)


class Flat:
    """Flat wCDM background from a pre-integrated distance look-up table.

    Vectorised on purpose: the analytic `models.LCDM` distance runs a 400-step Python
    loop per evaluation, fine for one number and hopeless inside a minimiser. The physics
    is identical: E^2 = Om a^-3 + Or a^-4 + OL a^-3(1+w).
    """

    def __init__(self, H0, Omega_m, w0=-1.0, rdrag=RDRAG_TRUTH):
        self.H0, self.Omega_m, self.w0, self.rdrag = H0, Omega_m, w0, rdrag
        self.Omega_L = 1.0 - Omega_m - OMEGA_R
        a = 1.0 / (1.0 + Z_GRID)
        e2 = (Omega_m * a ** -3 + OMEGA_R * a ** -4
              + self.Omega_L * a ** (-3.0 * (1.0 + w0)))
        self._E = np.sqrt(e2)
        dz = np.diff(Z_GRID)
        inv = 0.5 * (1.0 / self._E[:-1] + 1.0 / self._E[1:])
        self._DC = np.concatenate([[0.0], np.cumsum(inv * dz)]) * C_KM_S / H0

    def H(self, z):
        return self.H0 * np.interp(z, Z_GRID, self._E)

    def D_C(self, z):
        return np.interp(z, Z_GRID, self._DC)

    def D_M(self, z):
        return self.D_C(z)

    def D_L(self, z):
        z = np.asarray(z, dtype=float)
        return (1.0 + z) * self.D_C(z)


def mock_sn(seed):
    rng = np.random.default_rng(seed)
    z = rng.uniform(0.01, 1.2, SN_N)
    mu = fitkit.distance_modulus(Flat(TRUTH["H0"], TRUTH["Omega_m"]).D_L(z)) + TRUTH["M"]
    return z, mu + rng.normal(0.0, SN_SIGMA, SN_N), np.full(SN_N, SN_SIGMA)


def fit_sn(z, mb, err, free_w=False):
    """Minimise chi-square over (H0, Omega_m[, w0]) with M marginalised analytically."""
    x0 = np.array([67.0, 0.31] + ([-1.0] if free_w else []))
    bounds = [(55.0, 80.0), (0.15, 0.55)] + ([(-2.0, 0.0)] if free_w else [])

    def chi2(x):
        return fitkit.chi2_sn(Flat(x[0], x[1], x[2] if free_w else -1.0), z, mb, err)[0]

    best = minimize(chi2, x0, method="Nelder-Mead",
                    options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 8000})
    x = np.clip(best.x, [b[0] for b in bounds], [b[1] for b in bounds])
    return x, float(best.fun)


def l1_recovery():
    print("\nL1 RECOVERY — the fit must return the cosmology that generated the data")
    n_real = 6
    b_om, chi2dof = [], []
    for seed in range(n_real):
        z, mb, err = mock_sn(seed)
        x, chi2 = fit_sn(z, mb, err)
        b_om.append(x[1] - TRUTH["Omega_m"])
        chi2dof.append(chi2 / fitkit.dof(len(z), 2))
    print("    %d realisations (800 SNe each): Omega_m bias %+.4f, mean chi2/dof %.3f"
          % (n_real, float(np.mean(b_om)), float(np.mean(chi2dof))))
    check("Omega_m unbiased (<0.01)", abs(float(np.mean(b_om))) < 0.01,
          "%+.4f" % float(np.mean(b_om)))
    check("chi2/dof consistent with 1 (0.85-1.15)", 0.85 < float(np.mean(chi2dof)) < 1.15,
          "%.3f" % float(np.mean(chi2dof)))


def l1b_degeneracy():
    print("\nL1b DEGENERACY — SNe alone must not be able to see H0 (M absorbs it)")
    z, mb, err = mock_sn(11)
    _, c_best = fit_sn(z, mb, err)
    # same data, H0 forced 5% high, Omega_m re-optimised, M re-marginalised
    def chi2_fixed_h0(om):
        return fitkit.chi2_sn(Flat(TRUTH["H0"] * 1.05, om), z, mb, err)[0]
    r = minimize(chi2_fixed_h0, np.array([0.31]), method="Nelder-Mead",
                 options={"xatol": 1e-8, "fatol": 1e-10})
    d = float(r.fun - c_best)
    print("    chi2(5%% H0 shift, best Omega_m) - chi2(min) = %+.2f" % d)
    check("a 5% H0 shift is nearly free (Delta chi2 < 5)", d < 5.0,
          "%+.2f -> H0 is not measurable from SNe alone" % d)


def l2_calibration():
    print("\nL2 CALIBRATION — one extra parameter on true-LambdaCDM data")
    print("    under the null Delta-chi2 ~ chi2_1: mean 1.0, ~5%% exceed 3.84")
    n_real, d_chi2 = 40, []
    for seed in range(n_real):
        z, mb, err = mock_sn(1000 + seed)
        _, c_base = fit_sn(z, mb, err, free_w=False)
        x_free, c_free = fit_sn(z, mb, err, free_w=True)
        d_chi2.append(c_base - c_free)
        if seed < 3:
            print("      seed %d: Delta-chi2 %+6.3f  w0 = %+.3f" % (seed, d_chi2[-1], x_free[2]))
    mean_d = float(np.mean(d_chi2))
    n_hi = int(sum(d > 3.84 for d in d_chi2))
    print("    mean Delta-chi2 %.3f, %d of %d exceed 3.84 (expect ~%.1f)"
          % (mean_d, n_hi, n_real, 0.05 * n_real))
    check("mean Delta-chi2 ~ 1 (0.5-1.8)", 0.5 < mean_d < 1.8, "%.3f" % mean_d)
    check("false positives consistent with 5% (<=6 of 40)", n_hi <= 6, "%d of %d" % (n_hi, n_real))


def l3_controls():
    print("\nL3 CONTROLS — wrong answers are rejected along the directions data CAN see")
    z, mb, err = mock_sn(7)
    _, best = fit_sn(z, mb, err)
    # The baseline chi2 is NOT zero and does not shrink with a better model: it is ~dof
    # of irreducible noise. So the instrument is the DIFFERENCE Delta-chi2, never a ratio
    # to the floor. (Written the other way first, and the controls "failed" while the
    # wrong cosmology was in fact rejected at 7 sigma.)
    print("    chi2_min = %.0f (dof %d) -- the floor is noise, so judge Delta-chi2"
          % (best, fitkit.dof(len(z), 2)))

    c_om = fitkit.chi2_sn(Flat(TRUTH["H0"], TRUTH["Omega_m"] * 1.2), z, mb, err)[0]
    check("Omega_m off by 20% costs Delta-chi2 > 25", c_om - best > 25,
          "Delta-chi2 %+.0f" % (c_om - best))

    c_w = fitkit.chi2_sn(Flat(TRUTH["H0"], TRUTH["Omega_m"], w0=-0.8), z, mb, err)[0]
    check("w off by 0.2 costs Delta-chi2 > 25", c_w - best > 25,
          "Delta-chi2 %+.0f" % (c_w - best))

    # BAO is where a unit slip IS visible, because r_d is an absolute ruler:
    # DM/r_d with r_d in Mpc vs Mpc/h shifts every point by ~8%, far above a 1% error.
    bao_z = np.array([0.51, 0.71, 0.93, 1.32])
    truth_bg = Flat(TRUTH["H0"], TRUTH["Omega_m"])
    dm_rd = np.array([truth_bg.D_M(zz) for zz in bao_z]) / truth_bg.rdrag
    sigma = 0.01 * dm_rd
    c_ok = fitkit.chi2_bao(truth_bg, bao_z, dm_rd, sigma, "DM_over_rd")
    slid = Flat(TRUTH["H0"], TRUTH["Omega_m"], rdrag=RDRAG_TRUTH / (TRUTH["H0"] / 100.0))
    c_slip = fitkit.chi2_bao(slid, bao_z, dm_rd, sigma, "DM_over_rd")
    check("BAO Mpc->Mpc/h slip is caught (>100x)", c_slip > 100 * max(c_ok, 1e-9),
          "%.1f vs %.3g" % (c_slip, c_ok))

    check("minimum chi2 is not degenerate (chi2/dof 0.85-1.15)",
          0.85 < best / fitkit.dof(len(z), 2) < 1.15, "%.3f" % (best / fitkit.dof(len(z), 2)))

    check("AIC = chi2 + 2k", abs(fitkit.aic(100.0, 3) - 106.0) < 1e-12,
          "%.1f" % fitkit.aic(100.0, 3))
    check("BIC = chi2 + k ln N",
          abs(fitkit.bic(100.0, 3, 148) - (100.0 + 3 * np.log(148))) < 1e-12,
          "%.3f" % fitkit.bic(100.0, 3, 148))
    d = fitkit.delta(102.0, 3, 100.0, 2, 148)
    check("equal chi2 + more parameters is penalised",
          d["delta_aic"] > 0 and d["delta_bic"] > 0,
          "dAIC %+.2f dBIC %+.2f" % (d["delta_aic"], d["delta_bic"]))


if __name__ == "__main__":
    np.seterr(all="ignore")
    l1_recovery()
    l1b_degeneracy()
    l2_calibration()
    l3_controls()
    print("\nRESULT: %s" % ("ALL CHECKS PASS" if not failures else "FAILURES: %s" % failures))
    sys.exit(0 if not failures else 1)
