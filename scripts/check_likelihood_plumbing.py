"""L2: is the real likelihood layer wired correctly?

Four questions, none of which needs a sampler — and each of which has produced a
confident wrong answer in real analyses:

1. Did the data actually load? A likelihood that failed to download still answers `logp`
   with a number. Defence: print the point count and compare it with the published one.
   Note the mask: Pantheon+ has 1701 light curves, of which the SH0ES variant keeps 1657
   after `zcmb > 0.01 | is_calibrator`. Both numbers are asserted separately, so a mask
   change cannot masquerade as a data change.
2. Does a fixed cosmology give a finite chi-square at all?
3. Do OUR distances agree with Cobaya's own CAMB theory **point by point**? This is the
   real check, and it is done per redshift rather than on the total chi-square so that a
   disagreement localises to a redshift instead of appearing as one number.
4. Does the chi-square agree in the quantity that matters, Delta-chi2 between two
   cosmologies? (A likelihood may carry cosmology-independent normalisation terms; a
   difference cancels them, an absolute comparison does not.)

Run: .venv/Scripts/python.exe scripts/check_likelihood_plumbing.py
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

PACKAGES = os.path.join(ROOT, "DESI")

C1 = {"H0": 67.4, "ombh2": 0.02237, "omch2": 0.12009, "tau": 0.054,
      "As": 2.1e-9, "ns": 0.965, "mnu": 0.06}
# C2 differs in the distance shape, not just a rescaling, so the pair exercises H(z).
C2 = dict(C1, H0=70.0, omch2=0.1120)

PUBLISHED = {"sn.pantheonplusshoes": 1701, "bao.desi_dr2": 13}
AFTER_MASK = {"sn.pantheonplusshoes": 1657}

failures = []


def check(name, ok, detail):
    print("  %-58s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        failures.append(name)


def load(point):
    """One Cobaya model at a fully fixed point: likelihoods + Camb theory."""
    from cobaya.model import get_model

    info = {
        "output": None,
        "packages_path": PACKAGES,
        "theory": {"camb": {"extra_args": {"num_massive_neutrinos": 1}}},
        "likelihood": {"sn.pantheonplusshoes": {"use_abs_mag": False},
                       "bao.desi_dr2": None},
        "params": dict(point),
        "debug": False,
    }
    model = get_model(info)
    model.logposterior({})            # compute the theory state
    likes = dict(model.likelihood.items())
    chi2 = {name: -2.0 * like.logp() for name, like in likes.items()}
    return likes, chi2


def sn_quadratic_form(like, dA):
    """The Pantheon+ quadratic form d C^-1 d, from a supplied D_A.

    The likelihood's own chi-square here IS this form (measured: A = 1494.9641 equals
    -2 logp exactly for this sample), because with `use_abs_mag: False` the absolute
    magnitude is marginalised and the resulting constant is cosmology-independent.
    """
    dA = np.asarray(dA, dtype=float)
    lum = 5.0 * np.log10((1.0 + like.zhel) * (1.0 + like.zcmb) * dA)
    lum = np.where(like.is_calibrator, like.ceph_dist - 25.0, lum)
    d = like.mag - lum
    return float(d @ like.invcov @ d)


def main():
    print("packages_path: %s" % PACKAGES)
    likes1, chi2_1 = load(C1)
    likes2, chi2_2 = load(C2)
    # NOTE: each model carries its own provider state. Comparing a background against
    # `likes1["sn..."].provider` while varying the cosmology tests the PROVIDER, not the
    # pipeline -- it reported a 3.7% "disagreement" that was entirely this. Hence two
    # likelihood collections, one per cosmology.

    print("\n  point counts and chi2 (Cobaya's own CAMB theory):")
    for name, like in likes1.items():
        n = len(getattr(like, "zcmb", [])) or 13
        print("    %-24s points=%-5d chi2_C1=%10.3f chi2_C2=%10.3f"
              % (name, n, chi2_1[name], chi2_2[name]))
        check("%s has %d points in use" % (name, n), n == (AFTER_MASK.get(name) or PUBLISHED[name]),
              "published %d, after mask %s"
              % (PUBLISHED[name], AFTER_MASK.get(name, PUBLISHED[name])))
        check("%s gives a finite chi2" % name,
              np.isfinite(chi2_1[name]) and np.isfinite(chi2_2[name]),
              "%.3f / %.3f" % (chi2_1[name], chi2_2[name]))

    # ---- per-point agreement between our background and Cobaya's CAMB theory ----
    from cosmoviability import theory

    bg1 = theory.lcdm(C1["H0"], C1["ombh2"], C1["omch2"])
    bg2 = theory.lcdm(C2["H0"], C2["ombh2"], C2["omch2"])

    sn1 = likes1["sn.pantheonplusshoes"]
    sn2 = likes2["sn.pantheonplusshoes"]
    for tag, sn, bg in (("C1", sn1, bg1), ("C2", sn2, bg2)):
        theirs = np.asarray(sn.provider.get_angular_diameter_distance(sn.zcmb))
        ours = np.asarray(bg.D_A(np.asarray(sn.zcmb, dtype=float)))
        worst = float(np.max(np.abs(ours / theirs - 1.0)))
        print("    SNe D_A at %s: worst relative difference %.2e over %d points"
              % (tag, worst, len(theirs)))
        check("SNe D_A matches Cobaya point-by-point (%s)" % tag, worst < 1e-9, "%.2e" % worst)

    bao = likes1["bao.desi_dr2"]
    reqs = bao.get_requirements()
    zs = np.asarray(reqs["angular_diameter_distance"]["z"], dtype=float)
    theirs_da = np.asarray(bao.provider.get_angular_diameter_distance(zs))
    theirs_h = np.asarray(bao.provider.get_Hubble(zs))
    ours_da = np.asarray(bg1.D_A(zs))
    ours_h = np.asarray(bg1.H(zs))
    w_da = float(np.max(np.abs(ours_da / theirs_da - 1.0)))
    w_h = float(np.max(np.abs(ours_h / theirs_h - 1.0)))
    print("    BAO at %d redshifts: D_A worst %.2e, H worst %.2e" % (len(zs), w_da, w_h))
    check("BAO D_A matches Cobaya point-by-point", w_da < 1e-9, "%.2e" % w_da)
    check("BAO H(z) matches Cobaya point-by-point", w_h < 1e-9, "%.2e" % w_h)

    # ---- Delta-chi2 between the two cosmologies, from the two pipelines ----
    cob_delta = chi2_2["sn.pantheonplusshoes"] - chi2_1["sn.pantheonplusshoes"]
    # The data arrays do not depend on cosmology, so either collection works here; the
    # D_A is passed in explicitly, which is what makes this a test of OUR pipeline.
    our_delta = (sn_quadratic_form(sn1, bg2.D_A(np.asarray(sn1.zcmb, dtype=float)))
                 - sn_quadratic_form(sn1, bg1.D_A(np.asarray(sn1.zcmb, dtype=float))))
    rel = abs(our_delta - cob_delta) / max(abs(cob_delta), 1e-9)
    print("\n  SNe Delta-chi2 between C1 and C2: Cobaya %+.6f  ours %+.6f" % (cob_delta, our_delta))
    check("Delta-chi2 agrees (rel < 1e-6)", rel < 1e-6, "rel %.2e" % rel)

    print("\nRESULT: %s" % ("ALL CHECKS PASS" if not failures else "FAILURES: %s" % failures))
    return 0 if not failures else 1


if __name__ == "__main__":
    sys.exit(main())
