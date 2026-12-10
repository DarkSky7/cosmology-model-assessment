#!/usr/bin/env python3
"""Fast offline checks for the likelihood arithmetic. No CAMB, no data, no network.

Each one pins a statement that is easy to get silently wrong. Run:
    .venv/Scripts/python.exe tests/test_fitkit.py
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402

from cosmoviability import fitkit  # noqa: E402

FAILED = []


def check(name, ok, detail=""):
    print("%s %s%s" % ("PASS" if ok else "FAIL", name, ("  " + detail) if detail else ""))
    if not ok:
        FAILED.append(name)


class Toy:
    """Minimal background consistent by construction: D_C = (c/H0) z, H = 70, r_d = 147.

    It is a Hubble law at all z, which is exactly what the small-z limit test needs; the
    distance-modulus tests below only care that D_L = (1+z) D_C.
    """

    H0 = 70.0
    rdrag = 147.0
    _DC_PER_Z = fitkit.C_KM_S / H0

    def D_C(self, z):
        return np.asarray(z, dtype=float) * self._DC_PER_Z

    def D_M(self, z):
        return self.D_C(z)

    def D_L(self, z):
        return (1.0 + np.asarray(z, dtype=float)) * self.D_C(z)

    def H(self, z):
        return np.full_like(np.asarray(z, dtype=float), self.H0)


def test_distance_modulus_known_value():
    # D_L = 10 pc is the definition of mu = 0.  10 pc = 1e-5 Mpc.
    check("mu(10 pc) == 0", abs(fitkit.distance_modulus(np.array([1e-5]))[0]) < 1e-12)
    # D_L = 10 Mpc -> 5 log10(10) + 25 = 30
    check("mu(10 Mpc) == 30", abs(fitkit.distance_modulus(np.array([10.0]))[0] - 30.0) < 1e-12)


def test_marginalisation_matches_explicit_minimum():
    """A - B^2/C must equal the chi2 at the best-fit M found by brute force."""
    bg = Toy()
    z = np.array([0.1, 0.5, 1.0, 1.5])
    true_mu = fitkit.distance_modulus(bg.D_L(z))
    mb = true_mu + (-19.3) + np.array([0.02, -0.03, 0.01, -0.02])
    err = np.full(len(z), 0.1)

    chi2_marg, M_best = fitkit.chi2_sn(bg, z, mb, err)
    grid = np.linspace(-20.0, -18.5, 15001)
    brute = [np.sum(((mb - true_mu - M) / err) ** 2) for M in grid]
    i = int(np.argmin(brute))
    check("marginalised chi2 equals brute-force minimum",
          abs(chi2_marg - brute[i]) < 1e-6, "%.6f vs %.6f" % (chi2_marg, brute[i]))
    check("recovered M is the brute-force argument",
          abs(M_best - grid[i]) < 1e-3, "%.4f vs %.4f" % (M_best, grid[i]))


def test_information_criteria():
    check("AIC penalty is +2 per parameter", fitkit.aic(50.0, 4) - 50.0 == 8.0)
    check("BIC penalty is +k ln N",
          abs(fitkit.bic(50.0, 4, 100) - (50.0 + 4 * math.log(100))) < 1e-12)
    d = fitkit.delta(50.0, 4, 50.0, 3, 100)
    check("equal chi2, more parameters -> positive delta (model disfavoured)",
          d["delta_aic"] > 0 and d["delta_bic"] > 0, "dAIC %+.2f" % d["delta_aic"])
    d2 = fitkit.delta(40.0, 4, 50.0, 3, 100)
    check("chi2 improvement beats the penalty -> negative delta (model favoured)",
          d2["delta_aic"] < 0, "dAIC %+.2f" % d2["delta_aic"])


def test_dof_refuses_degenerate_fit():
    try:
        fitkit.dof(3, 3)
    except ValueError:
        check("dof refuses zero degrees of freedom", True)
    else:
        check("dof refuses zero degrees of freedom", False, "no exception")


def test_bao_units():
    bg = Toy()
    z = np.array([0.5])
    dm_rd = np.array([bg.D_M(0.5) / bg.rdrag])
    check("DM/r_d reproduces the input exactly",
          fitkit.chi2_bao(bg, z, dm_rd, np.array([1e-3]), "DM_over_rd") < 1e-9)
    dh_rd = np.array([fitkit.C_KM_S / bg.H(0.5) / bg.rdrag])
    check("DH/r_d reproduces the input exactly",
          fitkit.chi2_bao(bg, z, dh_rd, np.array([1e-3]), "DH_over_rd") < 1e-9)
    try:
        fitkit.chi2_bao(bg, z, dm_rd, np.array([1e-3]), "DM_over_h")
    except ValueError:
        check("unknown observable name is refused", True)
    else:
        check("unknown observable name is refused", False, "no exception")


def test_hubble_law_limit():
    """D_C ~ (c/H0) z at small z, for ANY background. Validates the integral."""
    bg = Toy()
    got, predicted = fitkit.hubble_law_limit(bg, z=1e-3)
    check("D_C -> (c/H0) z as z -> 0", abs(got / predicted - 1.0) < 1e-6,
          "ratio %.9f" % (got / predicted))


if __name__ == "__main__":
    test_distance_modulus_known_value()
    test_marginalisation_matches_explicit_minimum()
    test_information_criteria()
    test_dof_refuses_degenerate_fit()
    test_bao_units()
    test_hubble_law_limit()
    print("\n%d failed" % len(FAILED))
    sys.exit(0 if not FAILED else 1)
