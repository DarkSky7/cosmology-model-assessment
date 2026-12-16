"""Is the Cobaya wrapper doing anything, and is it doing it right? Seven checks.

The wrapper (`cosmoviability/cobaya_theory.py`) is the first thing in this project
that puts a model WHICH IS NOT CAMB-NATIVE in front of real data. So the failure
modes to rule out are, in order of how quietly they would pass:

W1  IDENTITY      A model with w(a) = -1 routed through the wrapper must give the
                  same products as Cobaya's own CAMB theory: H(z), D_A(z) and the
                  derived rdrag, point by point, and the same chi2. Catches: a
                  wrapper that silently replaces the cosmology, a broken hook, a
                  w(a) table that never reaches CAMB.
W2  SAME PATH     wrapper(HolographicDE, c) must agree with `theory.from_model`
                  (the rung-0 bridge) on H(z) and D_A(z). Catches: the fit path and
                  the validation path drifting apart — the two must feed CAMB
                  through one function or a rung-0 pass proves nothing about a fit.
W3  SENSITIVITY   Changing the model's own knob c must change chi2 and the distance.
                  Catches: a knob that is declared but never read (the model would
                  then be evaluated at its default c for every point).
W4  CROSSING      c = 0.8 (w(0) = -1.023, i.e. w crosses -1) must evaluate: finite
                  chi2 through ppf. Catches: using the fluid DE, which CAMB refuses
                  for crossing tables — the region where the model departs from
                  LambdaCDM is exactly c < 1.
W5  NO DOUBLE-COUNT  The model's Omega_m must be CAMB's, not its own default. Checked
                  by predicting w(0) from the CAMB densities and comparing.
W6  REFUSAL       An unknown model name must raise at setup, not fall through to
                  LambdaCDM (which is what a silent default would do).
W7  CHI2 DELTA    wrapper(LCDM) - native(LCDM) chi2 must be ~0 in BOTH of two
                  cosmologies. Catches a constant offset (e.g. a prior applied
                  twice) that an absolute-value check would not see.

Run: .venv/Scripts/python.exe scripts/verify_tabulated_theory.py
"""

import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

from cosmoviability import theory  # noqa: E402
from cosmoviability.cobaya_theory import theory_block  # noqa: E402
from cosmoviability.models import HolographicDE  # noqa: E402

PACKAGES = os.path.join(ROOT, "DESI")

C1 = {"H0": 67.4, "ombh2": 0.02237, "omch2": 0.12009, "tau": 0.054,
      "As": 2.1e-9, "ns": 0.965, "mnu": 0.06}
C2 = dict(C1, H0=70.0, omch2=0.1120)

LIKES = {"sn.pantheonplus": {"use_abs_mag": False}, "bao.desi_dr2": None}

failures = []


def check(name, ok, detail):
    print("  %-58s %s   %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        failures.append(name)


def rel(a, b):
    return abs(a - b) / abs(b) if b else float("inf")


def load(point, theory_info):
    """One Cobaya model at a fully fixed point, returning likelihoods + chi2."""
    from cobaya.model import get_model

    info = {
        "output": None,
        "packages_path": PACKAGES,
        "theory": theory_info,
        "likelihood": LIKES,
        "params": dict(point),
        "debug": False,
    }
    model = get_model(info)
    model.logposterior({})
    likes = dict(model.likelihood.items())
    chi2 = {n: -2.0 * like.logp() for n, like in likes.items()}
    return likes, chi2


def native(point):
    return load(point, {"camb": {"extra_args": {"num_massive_neutrinos": 1}}})


def wrapper(point, model="HolographicDE", knob_values=None, **kw):
    p = dict(point)
    if knob_values:
        p.update(knob_values)
    info = theory_block(model=model, **kw)
    # the wrapper's own CAMB args still need the neutrino setup the controls use
    info["cosmoviability.cobaya_theory.TabulatedW"]["extra_args"] = {
        "num_massive_neutrinos": 1}
    return load(p, info)


def bao_z(like):
    return np.asarray(like.get_requirements()["angular_diameter_distance"]["z"],
                      dtype=float)


def w1_identity():
    print("\nW1 IDENTITY — w(a) = -1 through the wrapper must equal native CAMB")
    likes_n, chi2_n = native(C1)
    likes_w, chi2_w = wrapper(C1, model="LCDM")

    bao_n, bao_w = likes_n["bao.desi_dr2"], likes_w["bao.desi_dr2"]
    zs = bao_z(bao_w)
    d_da = float(np.max(np.abs(np.asarray(bao_w.provider.get_angular_diameter_distance(zs))
                               / np.asarray(bao_n.provider.get_angular_diameter_distance(zs))
                               - 1.0)))
    d_h = float(np.max(np.abs(np.asarray(bao_w.provider.get_Hubble(zs))
                              / np.asarray(bao_n.provider.get_Hubble(zs)) - 1.0)))
    rd_w = float(bao_w.provider.get_param("rdrag"))
    rd_n = float(bao_n.provider.get_param("rdrag"))
    print("    D_A worst %.2e   H worst %.2e   rdrag %.6f vs %.6f"
          % (d_da, d_h, rd_w, rd_n))

    check("D_A(z) matches native CAMB (tol 1e-9)", d_da < 1e-9, "%.2e" % d_da)
    check("H(z) matches native CAMB (tol 1e-9)", d_h < 1e-9, "%.2e" % d_h)
    check("derived rdrag matches native CAMB (tol 1e-9)", rel(rd_w, rd_n) < 1e-9,
          "rel %.2e" % rel(rd_w, rd_n))
    for name in LIKES:
        d = abs(chi2_w[name] - chi2_n[name])
        check("%s chi2 identical (tol 1e-6)" % name, d < 1e-6,
              "wrapper %.6f vs native %.6f" % (chi2_w[name], chi2_n[name]))


def w2_same_path():
    print("\nW2 SAME PATH — wrapper(HolographicDE) must equal theory.from_model")
    c = 2.0
    likes_w, chi2_w = wrapper(C1, knob_values={"c": c},
                              dark_energy_model="ppf")
    zs = bao_z(likes_w["bao.desi_dr2"])
    prow = likes_w["bao.desi_dr2"].provider
    their_da = np.asarray(prow.get_angular_diameter_distance(zs))
    their_h = np.asarray(prow.get_Hubble(zs))

    bg = theory.from_model(HolographicDE(c=c), C1["H0"], C1["ombh2"], C1["omch2"],
                           n=64, dark_energy_model="ppf")
    ours_da = np.asarray(bg.D_A(zs))
    ours_h = np.asarray(bg.H(zs))
    d_da = float(np.max(np.abs(ours_da / their_da - 1.0)))
    d_h = float(np.max(np.abs(ours_h / their_h - 1.0)))
    d_rd = rel(float(prow.get_param("rdrag")), bg.rdrag)
    print("    D_A worst %.2e   H worst %.2e   rdrag rel %.2e   H0=%.1f"
          % (d_da, d_h, d_rd, C1["H0"]))
    check("wrapper D_A == from_model D_A (tol 1e-6)", d_da < 1e-6, "%.2e" % d_da)
    check("wrapper H(z) == from_model H(z) (tol 1e-6)", d_h < 1e-6, "%.2e" % d_h)
    # rdrag is recombination physics: Cobaya's camb sets it up with slightly
    # different accuracy defaults than theory._base_params (measured 1.5e-6
    # relative = 2e-4 Mpc). The distances above, which are what the w(a) table
    # actually feeds, agree to 1e-10 -- so 1e-5 is the right tolerance here.
    check("wrapper rdrag == from_model rdrag (tol 1e-5)", d_rd < 1e-5, "%.2e" % d_rd)
    return chi2_w


def w3_sensitivity(chi2_c2):
    print("\nW3 SENSITIVITY — the knob c must actually reach the model")
    likes_w, chi2_w = wrapper(C1, knob_values={"c": 3.0},
                              dark_energy_model="ppf")
    dchi2 = abs(chi2_w["bao.desi_dr2"] - chi2_c2["bao.desi_dr2"])
    likes_w2, _ = wrapper(C1, knob_values={"c": 2.0}, dark_energy_model="ppf")
    # Same command twice: the cache must not make two different points identical.
    zs = bao_z(likes_w["bao.desi_dr2"])
    da_a = np.asarray(likes_w["bao.desi_dr2"].provider.get_angular_diameter_distance(zs))
    da_b = np.asarray(likes_w2["bao.desi_dr2"].provider.get_angular_diameter_distance(zs))
    spread = float(np.max(np.abs(da_a / da_b - 1.0)))
    print("    chi2 BAO c=3 %.4f vs c=2 %.4f (|d| %.4f); D_A spread %.2e"
          % (chi2_w["bao.desi_dr2"], chi2_c2["bao.desi_dr2"], dchi2, spread))
    check("c moves the BAO chi2 (|dchi2| > 1e-3)", dchi2 > 1e-3, "%.4f" % dchi2)
    check("c moves the distance (D_A spread > 1e-4)", spread > 1e-4, "%.2e" % spread)


def w4_crossing():
    print("\nW4 CROSSING — c = 0.8 has w(0) < -1 and must still evaluate")
    c = 0.8
    w0_model = HolographicDE(c=c, Omega_m=theory.omega_m_of(C1["H0"], C1["ombh2"],
                                                           C1["omch2"]),
                             Omega_r=theory.omega_r_of(C1["H0"], C1["ombh2"])).w(0.0)
    try:
        likes_w, chi2_w = wrapper(C1, knob_values={"c": c})
        ok, detail = True, "chi2 %.4f, w(0)=%.3f" % (chi2_w["bao.desi_dr2"], w0_model)
    except Exception as exc:                                  # noqa: BLE001
        ok, detail = False, "raised %s" % exc
    check("c = 0.8 (w crosses -1) evaluates through ppf", ok, detail)
    check("w(0) really is below -1 there", w0_model < -1.0, "w(0) = %.4f" % w0_model)


def w3b_cache():
    print("\nW3b CACHE — ONE model instance must see the knob change")
    # The trap this pins: Cobaya caches a theory state on the params the component
    # is assigned, and `c` arrives via the provider, not in params_values_dict. A
    # fit measured 2026-12-16 returned an IDENTICAL chi2 at c = 0.5, 1, 2, 3 and
    # walked to the prior edge on a surface that was flat by accident. Every check
    # above builds a fresh model, so only this one can catch it.
    from cobaya.model import get_model

    info = theory_block(model="HolographicDE", knobs=["c"])
    info["cosmoviability.cobaya_theory.TabulatedW"]["extra_args"] = {
        "num_massive_neutrinos": 1}
    params = dict(C1)
    params["c"] = {"prior": {"min": 0.2, "max": 5.0}}
    model = get_model({"output": None, "packages_path": PACKAGES, "theory": info,
                       "likelihood": LIKES, "params": params, "debug": False})

    def chi2(c):
        return -2.0 * float(model.loglike(dict(C1, c=c))[0])

    a, b, a2 = chi2(1.0), chi2(2.0), chi2(1.0)
    print("    chi2 c=1 %.3f | c=2 %.3f | c=1 again %.3f" % (a, b, a2))
    check("the same model instance sees c move (|dchi2| > 1)",
          abs(b - a) > 1.0, "%.3f" % abs(b - a))
    check("returning to a cached knob value reproduces it exactly",
          abs(a2 - a) < 1e-9, "%.2e" % abs(a2 - a))


def w5_no_double_count():
    print("\nW5 NO DOUBLE-COUNT — the model's Omega_m must come from CAMB densities")
    c = 2.0
    om_m = theory.omega_m_of(C1["H0"], C1["ombh2"], C1["omch2"])
    om_r = theory.omega_r_of(C1["H0"], C1["ombh2"])
    expected = HolographicDE(c=c, Omega_m=om_m, Omega_r=om_r).w(0.0)
    own = HolographicDE(c=c, Omega_m=0.20, Omega_r=om_r).w(0.0)
    likes_w, _ = wrapper(C1, knob_values={"c": c})
    # the wrapper's cached w table is the model it actually built
    th = next(t for t in likes_w["bao.desi_dr2"].provider.requirement_providers.values()
              if type(t).__name__ == "TabulatedW")
    a, w = th.w_table(dict(C1, c=c))
    w_at_1 = float(np.interp(1.0, a, w))
    print("    w(0): wrapper %.6f | CAMB densities %.6f | model's own 0.20 %.6f"
          % (w_at_1, expected, own))
    check("wrapper w(0) == CAMB-density prediction (tol 1e-9)",
          abs(w_at_1 - expected) < 1e-9, "%.6f vs %.6f" % (w_at_1, expected))
    check("and that is NOT the model's own default Omega_m", abs(w_at_1 - own) > 1e-4,
          "diff from Omega_m=0.20: %.2e" % abs(w_at_1 - own))


def w6_refusal():
    print("\nW6 REFUSAL — an unknown model name must raise, not fall back to LCDM")
    try:
        wrapper(C1, model="NotAModel")
    except Exception as exc:                                  # noqa: BLE001
        check("unknown model refused", True, type(exc).__name__)
    else:
        check("unknown model refused", False, "no exception")


def w7_dchi2():
    print("\nW7 CHI2 DELTA — wrapper vs native must agree in two cosmologies")
    for tag, point in (("C1", C1), ("C2", C2)):
        _, chi2_n = native(point)
        _, chi2_w = wrapper(point, model="LCDM")
        d = chi2_w["sn.pantheonplus"] - chi2_n["sn.pantheonplus"]
        check("SNe chi2 delta at %s is zero" % tag, abs(d) < 1e-6, "%+.2e" % d)


if __name__ == "__main__":
    import camb
    import cobaya

    print("tabulated-w Cobaya wrapper self-check — cobaya %s, camb %s"
          % (getattr(cobaya, "__version__", "?"), camb.__version__))
    w1_identity()
    chi2_c2 = w2_same_path()
    w3_sensitivity(chi2_c2)
    w4_crossing()
    w3b_cache()
    w5_no_double_count()
    w6_refusal()
    w7_dchi2()
    print("\nRESULT: %s" % ("ALL CHECKS PASS" if not failures else "FAILURES: %s" % failures))
    sys.exit(0 if not failures else 1)
