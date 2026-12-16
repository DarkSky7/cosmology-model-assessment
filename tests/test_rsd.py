#!/usr/bin/env python3
"""Fast offline checks for the growth-rate likelihood. No CAMB, no network.

Pins the statements that are easy to get silently wrong in this module -- in particular
that the sigma8 marginalisation is exact (the model is linear in sigma8, so it must agree
with a brute-force minimum) and that the publication-year split is a real split.

Run:
    .venv/Scripts/python.exe tests/test_rsd.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402

from cosmoviability import rsd, theory  # noqa: E402

FAILED = []


def check(name, ok, detail=""):
    print("%s %s%s" % ("PASS" if ok else "FAIL", name, ("  " + detail) if detail else ""))
    if not ok:
        FAILED.append(name)


class FakeGrowth:
    """A background with an exactly known growth shape: D = 1/(1+z), f = 0.7."""

    S0 = 0.8
    F = 0.7

    def sigma8(self, z):
        return self.S0 / (1.0 + float(z))

    def fsigma8(self, z):
        return self.F * self.S0 / (1.0 + float(z))


def test_growth_shape_is_amplitude_free():
    bg = FakeGrowth()
    z = np.array([0.0, 0.5, 1.0])
    g = rsd.growth_shape(bg, z)
    want = FakeGrowth.F / (1.0 + z)
    check("growth_shape = f D/D0", np.allclose(g, want, rtol=1e-12),
          "got %s" % np.array2string(g, precision=4))


def test_marginalisation_matches_bruteforce():
    bg = FakeGrowth()
    s = rsd.load_kp2018()
    chi2_marg, A_hat = rsd.chi2_rsd(bg, s, sigma8=None)
    grid = np.linspace(A_hat - 0.5, A_hat + 0.5, 50001)
    brute = min(rsd.chi2_rsd(bg, s, sigma8=A)[0] for A in grid)
    check("analytic sigma8 marginalisation == brute force",
          abs(chi2_marg - brute) < 1e-6, "diff %.2e" % abs(chi2_marg - brute))
    check("A_hat is believable for this fake", 0.3 < A_hat < 1.0, "A_hat=%.4f" % A_hat)


def test_fixed_sigma8_is_a_direct_sum():
    bg = FakeGrowth()
    s = rsd.load_kp2018()
    chi2, A = rsd.chi2_rsd(bg, s, sigma8=0.8)
    g = rsd.growth_shape(bg, s.z)
    direct = float(np.sum(((s.fsigma8 - 0.8 * g) / s.sigma) ** 2))
    check("fixed sigma8 chi2 is the direct sum", abs(chi2 - direct) < 1e-12,
          "diff %.2e" % abs(chi2 - direct))
    check("A is echoed back", A == 0.8)


def test_dataset_shape_and_split():
    s = rsd.load_kp2018()
    check("63 points", len(s) == 63)
    check("sorted by z", bool(np.all(np.diff(s.z) >= 0)))
    check("all sigma positive", bool(np.all(s.sigma > 0)))
    sp = s.by_publication(20)
    e, l = sp["early"], sp["late"]
    check("early is 20 points", len(e) == 20)
    check("late is 20 points", len(l) == 20)
    check("early years precede late years",
          int(e.year.max()) <= int(l.year.min()),
          "early<=%d late>=%d" % (e.year.max(), l.year.min()))
    # the two subsets must differ -- otherwise the split is not a split
    check("early and late are different points",
          not np.allclose(np.sort(e.z), np.sort(l.z)))


def test_mahalanobis_identity_covariance():
    d = rsd.mahalanobis([0.0, 0.0], np.eye(2), [3.0, 4.0])
    check("mahalanobis with unit covariance is euclidean", abs(d - 5.0) < 1e-12,
          "got %.6f" % d)


def test_omega_m_round_trip():
    om = 0.30
    omch2 = rsd.ratio_lcdm_from_omega_m(om, H0=67.4, ombh2=0.02237)
    back = theory.omega_m_of(67.4, 0.02237, omch2)
    check("Omega_m round-trips through omch2", abs(back - om) < 1e-12,
          "%.12f" % back)
    try:
        rsd.ratio_lcdm_from_omega_m(0.001, H0=67.4, ombh2=0.02237)
    except ValueError:
        check("unreachable Omega_m is refused", True)
    else:
        check("unreachable Omega_m is refused", False, "no exception")


def test_desi_dr1_dataset():
    """The DESI DR1 loader: 6 bins, ascending z, spot values pinned to the paper's
    Appendix A datavector, positive diagonal sigmas."""
    d = rsd.load_desi_dr1()
    check("DESI DR1 has 6 bins", len(d) == 6, str(len(d)))
    check("DESI DR1 bins ascending in z", bool(np.all(np.diff(d.z) > 0)))
    check("DESI DR1 tracers in order",
          d.dataset == ["BGS", "LRG1", "LRG2", "LRG3", "ELG2", "QSO"], str(d.dataset))
    check("DESI DR1 BGS spot value 0.396326", abs(d.fsigma8[0] - 0.396326) < 1e-6)
    check("DESI DR1 QSO spot value 0.436849", abs(d.fsigma8[-1] - 0.436849) < 1e-6)
    check("DESI DR1 sigmas positive", bool(np.all(d.sigma > 0)))
    check("DESI DR1 source names the paper", "2411.12021" in d.source, d.source)


if __name__ == "__main__":
    test_growth_shape_is_amplitude_free()
    test_marginalisation_matches_bruteforce()
    test_fixed_sigma8_is_a_direct_sum()
    test_dataset_shape_and_split()
    test_mahalanobis_identity_covariance()
    test_omega_m_round_trip()
    test_desi_dr1_dataset()
    print("\n%d failed" % len(FAILED))
    sys.exit(0 if not FAILED else 1)
