"""Does the theory bridge actually work? Five checks, each of which can FAIL.

The rule this file is built on (see the measurement-integrity skill): a check is
evidence only if the other answer was possible. So every check below names the
wrong result it would have caught, and every one exits non-zero on failure.

V1  IDENTITY      A model whose w(a) is exactly -1, routed through the tabulated
                  w(a) bridge, must reproduce CAMB's own LambdaCDM. Catches: a
                  wrong a-vs-z mapping, a mis-ordered table, units, spline abuse.
                  This is the strongest check available because the correct answer
                  is produced by a completely different code path inside CAMB.
V2  CONVERGENCE   For a model with real w(a) evolution, refining the table must
                  shrink the error against a fine reference. Catches: a table that
                  is right by accident at one resolution (e.g. sampling in z
                  instead of a, which looks fine at coarse n and never converges).
V3  SENSITIVITY   A 1% change in H0 must move D_C(z=1) by ~1%. Catches: a harness
                  that reports a difference while measuring nothing (the no-op
                  that returns 0.0 for everything and looks reassuring).
V4  REFUSAL       Malformed tables must be refused, not quietly extrapolated.
                  Catches: the "spline tail manufactures agreement" failure.
V5  NO DOUBLE-COUNT  A model's Omega_m must be the CAMB-derived one, exactly.
                  Catches: the model's own default Omega_m silently outvoting the
                  sampled ombh2/omch2 — which would make every fit report a
                  cosmology nobody asked for.

Run: .venv/Scripts/python.exe scripts/verify_theory.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np  # noqa: E402

from cosmoviability import theory  # noqa: E402
from cosmoviability.models import LCDM, HolographicDE  # noqa: E402

H0 = 67.4
OMBH2 = 0.02237
OMCH2 = 0.12009
Z_GRID = [0.0, 0.1, 0.38, 0.51, 0.71, 0.93, 1.1, 1.32, 1.5, 2.0, 2.33]

failures = []


def check(name, ok, detail):
    print("  %-52s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        failures.append(name)


def rel(a, b):
    return abs(a - b) / abs(b) if b else float("inf")


def v1_identity():
    print("\nV1 IDENTITY — w(a) = -1 through the bridge must equal native CAMB LCDM")
    native = theory.lcdm(H0, OMBH2, OMCH2)
    bridged = theory.from_model(LCDM(Omega_m=0.315), H0, OMBH2, OMCH2, n=64)
    print("    native : %s" % native.identity())
    print("    bridged: %s" % bridged.identity())

    e_err = max(rel(bridged.E(z), native.E(z)) for z in Z_GRID)
    # D_C(z=0) is exactly 0, so a RELATIVE comparison there returns inf and reports a
    # catastrophe that is really a zero denominator. Distances are compared in Mpc
    # (absolute), which is the unit the BAO likelihood cares about anyway.
    d_abs = max(abs(bridged.D_C(z) - native.D_C(z)) for z in Z_GRID)
    d_err = max(rel(bridged.D_C(z), native.D_C(z)) for z in Z_GRID if z > 0)
    r_err = rel(bridged.rdrag, native.rdrag)

    check("E(z) agrees with native CAMB (tol 1e-6)", e_err < 1e-6, "max rel %.2e" % e_err)
    check("D_C(z) agrees within 1e-6 Mpc", d_abs < 1e-6, "max |diff| %.2e Mpc (rel %.2e at z>0)"
          % (d_abs, d_err))
    check("r_drag agrees with native CAMB (tol 1e-6)", r_err < 1e-6, "max rel %.2e" % r_err)


def v2_convergence():
    print("\nV2 CONVERGENCE — a model with real w(a) evolution must converge with n")
    ref = theory.from_model(HolographicDE(c=2.0), H0, OMBH2, OMCH2,
                            n=512, a_min=1e-5)
    rows = []
    for n in (8, 16, 32, 64, 128):
        b = theory.from_model(HolographicDE(c=2.0), H0, OMBH2, OMCH2, n=n)
        rows.append((n, rel(b.D_C(1.0), ref.D_C(1.0)), rel(b.E(1.0), ref.E(1.0))))
    for n, d, e in rows:
        print("    n=%-4d D_C(1) rel err %9.2e   E(1) rel err %9.2e" % (n, d, e))
    errs = [r[1] for r in rows]
    check("error shrinks monotonically with n", all(b < a for a, b in zip(errs, errs[1:])),
          "errors %s" % ["%.1e" % e for e in errs])
    check("n=128 within 1e-4 of the fine reference", errs[-1] < 1e-4,
          "%.2e" % errs[-1])


def v3_sensitivity():
    print("\nV3 SENSITIVITY — the harness must SEE a 1% change in H0")
    a = theory.lcdm(H0, OMBH2, OMCH2)
    b = theory.lcdm(H0 * 1.01, OMBH2, OMCH2)
    d = rel(b.D_C(1.0), a.D_C(1.0))
    check("H0 +1% moves D_C(1) by >0.5%", d > 0.005, "%.3f%%" % (100 * d))
    same = rel(a.D_C(1.0), a.D_C(1.0))
    check("identical input gives identical output", same == 0.0, "%.1e" % same)


def v4_refusal():
    print("\nV4 REFUSAL — malformed w(a) tables must raise, not extrapolate")
    cases = [
        ("descending a", dict(a=np.array([1.0, 0.5, 1e-3]), w=np.array([-1.0, -1.0, -1.0]))),
        ("two samples", dict(a=np.array([1e-3, 1.0]), w=np.array([-1.0, -1.0]))),
        ("a above 1", dict(a=np.array([0.5, 0.9, 1.2]), w=np.array([-1.0, -1.0, -1.0]))),
        ("length mismatch", dict(a=np.array([1e-3, 0.5, 1.0]), w=np.array([-1.0, -1.0]))),
    ]
    for label, kw in cases:
        try:
            theory.from_w_table(H0, OMBH2, OMCH2, **kw)
        except ValueError:
            print("  %-52s PASS   ValueError" % label)
        else:
            check("refuses %s" % label, False, "no exception raised")


def v5_no_double_count():
    print("\nV5 NO DOUBLE-COUNT — model densities must come from CAMB's parameters")
    want = theory.omega_m_of(H0, OMBH2, OMCH2)
    # A model built with a deliberately wrong Omega_m must not keep it.
    wrong = HolographicDE(Omega_m=0.20, c=2.0)
    rebuilt = theory.rebuild_with_densities(wrong, want, theory.omega_r_of(H0))
    check("Omega_m overridden by CAMB densities", abs(rebuilt.Omega_m - want) < 1e-12,
          "model %.6f vs CAMB %.6f" % (rebuilt.Omega_m, want))
    check("free knob c preserved", abs(rebuilt.c - 2.0) < 1e-12, "c=%.3f" % rebuilt.c)
    check("Omega_DE0 still closes the universe",
          abs(rebuilt.Omega_m + rebuilt.Omega_DE0 + rebuilt.Omega_r - 1.0) < 1e-12,
          "sum = %.15f" % (rebuilt.Omega_m + rebuilt.Omega_DE0 + rebuilt.Omega_r))


if __name__ == "__main__":
    print("theory bridge self-check — CAMB %s" % __import__("camb").__version__)
    v1_identity()
    v2_convergence()
    v3_sensitivity()
    v4_refusal()
    v5_no_double_count()
    print("\nRESULT: %s" % ("ALL CHECKS PASS" if not failures else "FAILURES: %s" % failures))
    sys.exit(0 if not failures else 1)
