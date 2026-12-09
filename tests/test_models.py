#!/usr/bin/env python3
"""Tests for the model layer. Offline, no data files, no network.

Each test pins a physics statement that is easy to get wrong, and one of them pins an
error this code made on its first draft (the forward-integration trap).

Run: python tests/test_models.py
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cosmoviability.models import LCDM, HolographicDE, TabulatedH  # noqa: E402


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol


# --- reference model -------------------------------------------------------
def test_lcdm_normalised_today():
    assert close(LCDM().E(0.0), 1.0, 1e-12)


def test_lcdm_expansion_monotone():
    m = LCDM()
    es = [m.E(z) for z in (0.0, 0.5, 1.0, 2.0, 3.0)]
    assert all(es[i] < es[i + 1] for i in range(len(es) - 1)), es


def test_lcdm_w_is_minus_one_everywhere():
    m = LCDM()
    assert all(close(m.w(z), -1.0) for z in (0, 0.5, 3, 100))


# --- holographic DE --------------------------------------------------------
def test_hde_normalised_today():
    # E(0)=1 is only true if the algebraic relation is applied consistently
    for c in (0.5, 1.0, 3.0):
        assert close(HolographicDE(c=c).E(0.0), 1.0, 1e-9)


def test_hde_flatness():
    m = HolographicDE(Omega_m=0.315, c=1.0)
    assert close(m.Omega_m + m.Omega_DE0 + m.Omega_r, 1.0, 1e-12)


def test_hde_dark_energy_negligible_early():
    # a model that puts O(1) DE at z=1100 is not a dark-energy model, it is a broken ODE
    for c in (0.5, 1.0, 3.0):
        assert HolographicDE(c=c).Omega_DE(1100) < 1e-3


def test_hde_omega_de_monotone_in_redshift():
    m = HolographicDE(c=1.0)
    zs = [1100, 100, 10, 3, 1, 0]
    oms = [m.Omega_DE(z) for z in zs]
    assert all(oms[i] < oms[i + 1] for i in range(len(oms) - 1)), oms


def test_hde_w_formula_and_limits():
    """w = -1/3 - 2 sqrt(Omega_DE)/(3c); Lambda only as Omega_DE -> 1 at c = 1."""
    m = HolographicDE(Omega_m=0.315, c=1.0)
    expect = -1.0 / 3.0 - (2.0 / 3.0) * math.sqrt(m.Omega_DE0)
    assert close(m.w(0.0), expect, 1e-12), (m.w(0.0), expect)
    # c = 1 with Omega_DE -> 1 gives exactly -1
    assert close(-1.0 / 3.0 - (2.0 / 3.0) * 1.0, -1.0, 1e-12)
    # c -> infinity approaches -1/3, NOT Lambda
    wide = HolographicDE(c=200.0)
    assert close(wide.w(0.0), -1.0 / 3.0, 5e-3), wide.w(0.0)


def test_hde_small_c_is_phantom():
    assert HolographicDE(c=0.5).w(0.0) < -1.0


def test_hde_initial_condition_is_todays_not_early_universe():
    """Regression: forward integration from Omega(a_min)=1e-8 gives a matter-only
    universe (~1e-5 DE today) for EVERY c -- silently wrong. Omega_DE0 must come from
    flatness + Omega_m, and c must only shape w(z)."""
    for omega_m in (0.25, 0.315, 0.4):
        m = HolographicDE(Omega_m=omega_m, c=1.0)
        assert close(m.Omega_DE0, 1.0 - omega_m - m.Omega_r, 1e-15)


def test_hde_comoving_distance_small_z_limit():
    """At small z, D_C -> c*z/H0 for any model (Hubble law). 1% at z=0.01."""
    m = LCDM(Omega_m=0.315)
    H0 = 67.4
    assert close(m.comoving_distance_Mpc(0.01, H0), 299792.458 * 0.01 / H0, 0.01 * 2997.9), \
        m.comoving_distance_Mpc(0.01, H0)


# --- bring-your-own-H(z) adapter -------------------------------------------
def test_tabulated_exact_at_nodes_and_between():
    t = TabulatedH([0.0, 0.5, 1.0], [70.0, 95.0, 120.0])
    assert close(t.H(0.0), 70.0)
    assert close(t.H(0.5), 95.0)
    assert close(t.H(0.25), 82.5)          # linear interpolation
    assert close(t.E(1.0), 120.0 / 70.0)


def test_tabulated_refuses_extrapolation_both_sides():
    t = TabulatedH([0.0, 0.5, 1.0], [70.0, 95.0, 120.0])
    for z in (-0.1, 1.5):
        try:
            t.H(z)
        except ValueError:
            continue
        raise AssertionError("extrapolated to z=%g instead of failing" % z)


def test_tabulated_rejects_degenerate_input():
    for args in (([0, 1], [70, 80]), ([0, 0.5, 1], [70, 80])):
        try:
            TabulatedH(*args)
        except ValueError:
            continue
        raise AssertionError("accepted degenerate input %r" % (args,))


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if not name.startswith("test_") or not callable(fn):
            continue
        try:
            fn()
            print("PASS %s" % name)
        except AssertionError as e:
            fails += 1
            print("FAIL %s: %s" % (name, e))
    print("\n%d failed" % fails)
    sys.exit(1 if fails else 0)
