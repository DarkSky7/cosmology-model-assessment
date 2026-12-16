"""First fit of a model CAMB cannot be told about natively: HolographicDE (c).

Same fitting protocol as the Stage-1b controls (`run_fit.fit` is imported and its
`builder` swapped, so the minimiser, the Hessian ladder and the PASS/BOUNDED/FLAT
classification are literally the same code), the same PACKAGES data, the same
fixed ombh2 h^2 = 0.02237. What differs is the theory block: Cobaya's `camb` is
replaced by `cosmoviability.cobaya_theory.TabulatedW`, which feeds CAMB the
model's w(a) table per parameter point.

    HolographicDE : H0, omch2, c   (k = 3)   against  Lambda-CDM: H0, omch2 (k = 2)

PRIOR, stated because c is a real parameter and its range is a choice:
    c in [0.2, 5.0], uniform, starting at 1.0. The literature range is O(1); the
    edges are wide and explicit so a fit that runs to one is visible. c -> large
    is NOT Lambda-CDM in this model (w -> -1/3), and c = 1 is Lambda-CDM only in
    the DE-saturated limit, so the family does not contain the null hypothesis at
    any finite c -- which is why the comparison is Delta-chi2/Delta-AIC/Delta-BIC
    against the control, never a nested-model likelihood ratio.

HONEST SCOPE
    * Best fit + marginalised (inverse-Hessian) errors. No sampled posterior, so no
      credible interval is claimed; Stage 4 is where sampling belongs.
    * No Bayes factor (needs nested sampling).
    * Every combination in DATASETS is reported, never the best one.
    * The C6b part of the perturbation sector is still UNMENTIONED, so no verdict on
      viability is issued here (that is the ledger's job and it is unchanged).

Run: .venv/Scripts/python.exe scripts/run_model_fit.py
"""

import json
import logging
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import run_fit as RF                                    # noqa: E402
from cosmoviability import fitkit                       # noqa: E402
from cosmoviability.cobaya_theory import theory_block   # noqa: E402

MODEL = "HolographicDE"
KNOBS = ["c"]
FREE = ["H0", "omch2", "c"]
DATASETS = ("bao", "pp_bao")
REPORTS = os.path.join(ROOT, "reports")


def builder(free, like_block, ppf=False, n_extra=0):
    """Cobaya model whose theory is the tabulated-w wrapper (not Camb)."""
    from cobaya.model import get_model

    params = dict(RF.FIXED)
    for name in free:
        lo, hi = RF.BOUNDS[name]
        params[name] = {"prior": {"min": lo, "max": hi}}

    theory = theory_block(model=MODEL, knobs=KNOBS, dark_energy_model="ppf")
    theory["cosmoviability.cobaya_theory.TabulatedW"]["extra_args"] = {
        "num_massive_neutrinos": 1}
    info = {"output": None, "packages_path": RF.PACKAGES, "theory": theory,
            "likelihood": like_block, "params": params, "debug": False}
    model = get_model(info)
    n_data = 0
    for like in dict(model.likelihood.items()).values():
        z = getattr(like, "zcmb", None)
        n_data += len(z) if z is not None else 13
    return model, n_data + n_extra


def main():
    logging.getLogger("cobaya").setLevel(logging.ERROR)
    t0 = time.time()
    controls = json.load(open(os.path.join(REPORTS, "control_fits.json"),
                              encoding="utf-8"))

    fits, deltas = {}, {}
    for ds in DATASETS:
        rep = RF.fit("%s(c)" % MODEL, FREE, ds, adaptive_hessian=True,
                     builder=builder)
        fits[ds] = rep
        ctrl = controls["fits"].get("%s|lcdm" % ds)
        if ctrl is None:
            continue
        dk = rep["k"] - ctrl["k"]
        deltas[ds] = {
            "control": "Lambda-CDM (%s)" % ctrl["model"],
            "control_k": ctrl["k"], "model_k": rep["k"],
            "chi2_control": ctrl["chi2_min"], "chi2_model": rep["chi2_min"],
            "delta_chi2": ctrl["chi2_min"] - rep["chi2_min"],
            "delta_aic": ctrl["aic"] - rep["aic"],
            "delta_bic": ctrl["bic"] - rep["bic"],
            "delta_dof": dk,
            "c_at_bound": "c" in rep.get("at_bound", []),
        }

    payload = {
        "date": time.strftime("%Y-%m-%d"),
        "slug": "holographic_de",
        "model": MODEL, "knobs": KNOBS, "free": FREE,
        "prior": {"c": list(RF.BOUNDS["c"]), "uniform": True,
                  "note": "range is a stated choice, not a measurement"},
        "ombh2_fixed": RF.OMBH2,
        "fits": fits, "deltas": deltas,
        "not_claimed": ["sampled posterior", "credible interval", "Bayes factor",
                        "viability verdict"],
        "wall_seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(REPORTS, "holographic_de.json"), "w",
              encoding="utf-8") as fh:
        json.dump(payload, fh, indent=1, sort_keys=True)

    lines = []
    A = lines.append
    A("# HolographicDE (c) on the real likelihoods — first non-CAMB-native fit")
    A("")
    A("**Date:** %s · **model** Li (2004) event-horizon holographic dark energy, "
      "flat · **knob** c · **theory** `cosmoviability.cobaya_theory.TabulatedW` "
      "(w(a) table per point, `dark_energy_model: ppf`) · **wall** %s s"
      % (payload["date"], payload["wall_seconds"]))
    A("")
    A("Fit protocol, data (`DESI/`, git-ignored) and fixed parameters are the")
    A("Stage-1b controls' own (`run_fit.fit`, `builder` swapped). **ombh2 h^2 =** ")
    A("%.5f fixed and ASSUMED. **Prior:** c uniform in [%g, %g], start 1.0."
      % (RF.OMBH2, RF.BOUNDS["c"][0], RF.BOUNDS["c"][1]))
    A("")
    A("## Results")
    A("")
    A("| dataset | k | chi2_min | dof | chi2/dof | c | Delta-chi2 | Delta-AIC | Delta-BIC |")
    A("|---|---|---|---|---|---|---|---|---|")
    for ds in DATASETS:
        r = fits[ds]
        d = deltas.get(ds, {})
        cval = r["params"].get("c", {})
        cs = ("%.4f" % cval.get("value")) if cval else "?"
        if cval.get("sigma") is not None:
            cs += " +- %.4f" % cval["sigma"]
        A("| %s | %d | %.3f | %d | %.3f | %s | %+.3f | %+.2f | %+.2f |"
          % (ds, r["k"], r["chi2_min"], r["dof"], r["chi2_per_dof"], cs,
             d.get("delta_chi2", float("nan")), d.get("delta_aic", float("nan")),
             d.get("delta_bic", float("nan"))))
    A("")
    A("Delta = control minus model, so **positive** means the model fits better.")
    A("")
    for ds in DATASETS:
        r = fits[ds]
        A("### %s — %s" % (ds, r["dataset_label"]))
        A("")
        for p, s in r["params"].items():
            sig = ("%.6f" % s["sigma"]) if s["sigma"] is not None else "not a measurement"
            note = "" if s["reliable"] else "  (%s)" % s["sigma_kind"]
            A("- **%s** = %.6f +- %s%s" % (p, s["value"], sig, note))
        A("- Omega_m = %.4f (from H0, omch2, ombh2)" % r["omega_m"])
        A("- per-likelihood chi2: %s" % json.dumps(r["chi2_parts"]))
        if r.get("at_bound"):
            A("- **at prior bound: %s**" % r["at_bound"])
        if r.get("unreliable"):
            A("- unreliable axes: %s" % json.dumps(r["unreliable"]))
        A("")
    A("## What this does NOT say")
    A("")
    A("- No sampled posterior (Stage 4), so no credible interval and no error bar on")
    A("  anything flagged unreliable; the sigmas above are marginalised inverse-Hessian")
    A("  errors and nothing more.")
    A("- No Bayes factor: that needs nested sampling, and this family does not contain")
    A("  Lambda-CDM (w -> -1/3 as c grows; c = 1 is Lambda-CDM only in the DE-saturated")
    A("  limit), so Delta-chi2/Delta-AIC/Delta-BIC against the control is the honest")
    A("  comparison available here.")
    A("- No viability verdict: C6b (lensing, C_ell spectra, scale dependence) is")
    A("  UNMENTIONED, and the ledger is unchanged by this report.")
    A("")

    with open(os.path.join(REPORTS, "holographic_de.md"), "w",
              encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\nwrote reports/holographic_de.{md,json}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
