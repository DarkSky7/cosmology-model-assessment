"""Stage 1b close-out: Lambda-CDM and w0waCDM control fits on the REAL likelihoods.

First script in the project that fits real data instead of verifying a fit. Two controls,
same harness, same data, one differing object: the number of dark-energy parameters.

    Lambda-CDM : H0, omch2            (k = 2)
    w0waCDM    : H0, omch2, w, wa     (k = 4)

DELIBERATE CHANGES AFTER THE FIRST RUN (each was measured, not assumed)
  1. omega_b h^2 is FIXED at 0.02237 and declared ASSUMED. First run freed it and the
     minimiser drove it to the prior bound 0.028 in every fit: SNe+BAO cannot constrain
     it, so it was being used as a free knob to reconcile H0 with BAO (BAO chi2 came out
     at 11 for 13 points -- over-fit by an unphysical direction). A background-only
     dataset must not be handed a parameter it cannot see.
  2. The sigma check is no longer "move one parameter by 1 sigma, expect dchi2=1". That
     is the CONDITIONAL direction; the Hessian gives the MARGINALISED covariance, and for
     correlated parameters the two differ by 1/(1-rho^2). First run "failed" the old check
     at dchi2 = 18 while being correct. The correct test is to step along the COVARIANCE
     EIGENVECTORS, where dchi2 = 1 exactly for a quadratic.
  3. Pantheon+SH0ES is not a neutral SNe sample: it injects the local H0 measurement, so
     H0 ~ 73.4 is that prior, not a fit. It is kept, but as the C5 dataset-variation row,
     not as the primary.

HONEST SCOPE
  * MINIMISATION, not sampling. Best-fit point + Gaussian (Hessian) errors. The errors are
    MARGINALISED (from the inverse Hessian), not profile-likelihood, and no credible
    interval is claimed.
  * NO Bayes factor: evidence needs nested sampling (Stage 4). AIC/BIC are computable from
    chi2_min and k alone.
  * The BAO-only w0waCDM row IS a published anchor (DESI DR2 Results II, arXiv:2503.14738
    Eq. 23): w0 = -0.48 (+0.35/-0.17), wa < -1.34. Our best fit must land in that interval
    or the BAO plumbing is wrong. That is the one row here that can be checked against
    someone else's number.

Trap recorded so it is not rediscovered: CAMB's parameter is `w`, not `w0`. Passing `w0`
to Cobaya's camb theory is silently ignored, the model stays Lambda-CDM, and the fit then
looks beautifully consistent with w = -1.

Run: .venv/Scripts/python.exe scripts/run_fit.py
"""

import json
import logging
import os
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from cosmoviability import fitkit  # noqa: E402

PACKAGES = os.path.join(ROOT, "DESI")
REPORTS = os.path.join(ROOT, "reports")

OMBH2 = 0.02237          # fixed; declared ASSUMED (see header note 1)
FIXED = {"tau": 0.054, "As": 2.1e-9, "ns": 0.965, "ombh2": OMBH2}

BOUNDS = {
    "H0": (55.0, 85.0),
    "omch2": (0.08, 0.16),
    "w": (-3.0, 0.0),
    "wa": (-3.0, 3.0),
    # HolographicDE's own knob (run_model_fit.py). Prior, not a measurement:
    # the literature range for c is O(1); the edges are wide and explicit so a
    # best fit landing on one is visible rather than hidden.
    "c": (0.2, 5.0),
    # Only freed when a compressed-CMB prior is present -- that prior is what
    # constrains omega_b h^2, so the "don't hand a parameter to a dataset that
    # cannot see it" rule is satisfied rather than bypassed.
    "ombh2": (0.0200, 0.0255),
}

LCDM = ["H0", "omch2"]
W0WA = ["H0", "omch2", "w", "wa"]

START = {"H0": 68.0, "omch2": 0.12, "w": -1.0, "wa": 0.0, "ombh2": 0.02237,
         "c": 1.0}

DATASETS = {
    "bao": {
        "label": "DESI DR2 BAO only (13)",
        "like": {"bao.desi_dr2": None},
        "published_anchor": True,
    },
    "pp_bao": {
        "label": "Pantheon+ (M marg.) + DESI DR2 BAO",
        "like": {"sn.pantheonplus": {"use_abs_mag": False}, "bao.desi_dr2": None},
        "published_anchor": False,
    },
    "ppshoes_bao": {
        "label": "Pantheon+SH0ES + DESI DR2 BAO",
        "like": {"sn.pantheonplusshoes": {"use_abs_mag": False}, "bao.desi_dr2": None},
        "published_anchor": False,
    },
}

# DESI DR2 Results II (arXiv:2503.14738) Eq. 23, w0waCDM, DESI BAO alone.
ANCHOR_W0 = (-0.48, 0.35, -0.17)   # central, upper, lower

BIG = 1e12


def build(free, like_block, ppf=False, n_extra=0):
    from cobaya.model import get_model

    extra = {"num_massive_neutrinos": 1}
    if ppf:
        extra["dark_energy_model"] = "ppf"

    params = dict(FIXED)
    for name in free:
        lo, hi = BOUNDS[name]
        params[name] = {"prior": {"min": lo, "max": hi}}

    info = {
        "output": None,
        "packages_path": PACKAGES,
        "theory": {"camb": {"extra_args": extra}},
        "likelihood": like_block,
        "params": params,
        "debug": False,
    }
    model = get_model(info)
    n_data = 0
    for like in dict(model.likelihood.items()).values():
        z = getattr(like, "zcmb", None)
        n_data += len(z) if z is not None else 13
    # A compressed-CMB prior contributes 3 gaussian constraints, which the
    # zcmb/13 heuristic above cannot know -- the caller states the count.
    return model, n_data + n_extra


class Objective:
    """chi2 = -2 ln L, box enforced, evaluation count exposed."""

    def __init__(self, model, free):
        self.model = model
        self.free = list(free)
        self.n_eval = 0
        self.best = BIG
        self.t0 = time.time()

    def chi2(self, theta):
        self.n_eval += 1
        vec = np.asarray(theta, dtype=float)
        for name, val in zip(self.free, vec):
            lo, hi = BOUNDS[name]
            if not np.isfinite(val) or val < lo or val > hi:
                return BIG
        params = dict(FIXED)
        params.update({n: float(v) for n, v in zip(self.free, vec)})
        try:
            res = self.model.loglike(params)
        except Exception:
            return BIG
        loglike = res[0] if isinstance(res, tuple) else res
        if not np.isfinite(loglike):
            return BIG
        chi2 = -2.0 * float(loglike)
        if chi2 < self.best - 0.01:      # only report real progress
            self.best = chi2
            print("    chi2 %9.3f  (eval %d, %.0fs)  %s"
                  % (chi2, self.n_eval, time.time() - self.t0,
                     " ".join("%s=%.5g" % (n, params[n]) for n in self.free)), flush=True)
        return chi2

    def __call__(self, theta):
        return self.chi2(theta)


def hessian(f, theta0, h_rel=2e-3):
    """Central-difference Hessian of chi2 at theta0. cov = 2 * inv(H)."""
    n = len(theta0)
    theta0 = np.asarray(theta0, dtype=float)
    H = np.zeros((n, n))
    steps = np.maximum(np.abs(theta0) * h_rel, 1e-6)
    f0 = f(theta0)
    for i in range(n):
        ei = np.zeros(n)
        ei[i] = steps[i]
        H[i, i] = (f(theta0 + ei) - 2.0 * f0 + f(theta0 - ei)) / steps[i] ** 2
        for j in range(i + 1, n):
            ej = np.zeros(n)
            ej[j] = steps[j]
            H[i, j] = H[j, i] = (f(theta0 + ei + ej) - f(theta0 + ei - ej)
                                 - f(theta0 - ei + ej) + f(theta0 - ei - ej)) / (
                4.0 * steps[i] * steps[j])
    return H


def fit(model_name, free, ds_key, ppf=False, adaptive_hessian=False, builder=None):
    # ds_key may be a key into DATASETS (Stage 1b rows) or a dataset dict (Stage 2
    # CMB rows, which live in run_cmb_fits.py). Behaviour for a key is unchanged.
    # `builder` lets another script (run_model_fit.py) swap the theory block in
    # while keeping this fitting protocol -- same minimiser, same Hessian ladder,
    # same PASS/BOUNDED/FLAT classification -- so a model fit and its control are
    # produced by one implementation and are comparable by construction.
    build_ = builder or build
    ds = DATASETS[ds_key] if isinstance(ds_key, str) else ds_key
    print("\n=== %s on %s  (k=%d: %s) ===" % (model_name, ds["label"], len(free),
                                             ", ".join(free)), flush=True)
    model, n_data = build_(free, ds["like"], ppf=ppf, n_extra=ds.get("n_extra", 0))
    obj = Objective(model, free)

    x0 = np.array([START[p] for p in free], dtype=float)
    best = minimize(obj, x0, method="Powell", bounds=[BOUNDS[p] for p in free],
                    options={"maxfev": 900, "xtol": 1e-5, "ftol": 1e-8})
    best = minimize(obj, best.x, method="L-BFGS-B", bounds=[BOUNDS[p] for p in free],
                    options={"maxiter": 600, "ftol": 1e-13})
    chi2_min = float(best.fun)
    theta = np.asarray(best.x, dtype=float)

    # The finite-difference step must sometimes be CHOSEN, not assumed. A tight
    # compressed-CMB prior makes chi2 curve on a ~1e-4 relative scale in theta_*, and
    # at h_rel=2e-3 the Hessian is then noise-dominated: measured 2026-12-12, H0 and wa
    # came back FLAT on BAO+CMB and one CHW leg came back non-positive-definite, purely
    # from step size. Stage 1b keeps the historical single step so its published report
    # stays byte-reproducible; Stage 2 opts in to the ladder below.
    def _cov_of(Ht):
        try:
            c = 2.0 * np.linalg.inv(Ht)
            e = np.sqrt(np.diag(c))
            if not np.all(np.isfinite(e)) or np.any(np.diag(c) < 0):
                return None
            if not np.all(np.linalg.eigvalsh(c) > 0):
                return None
            return c, e
        except np.linalg.LinAlgError:
            return None

    def _axis_kinds(c):
        """PASS / BOUNDED / FLAT along each covariance eigenvector (same rule as below)."""
        vals, vecs = np.linalg.eigh(c)
        out = []
        for i in range(len(free)):
            step = np.sqrt(max(vals[i], 0.0)) * vecs[:, i]
            up = obj.chi2(theta + step) - chi2_min
            dn = obj.chi2(theta - step) - chi2_min
            if up > BIG / 2 or dn > BIG / 2:
                out.append("BOUNDED")
            elif not (0.8 <= max(abs(up), abs(dn)) <= 1.25):
                out.append("FLAT")
            else:
                out.append("PASS")
        return out

    h_rel_used = 2e-3
    H = cov = None
    err = np.full(len(free), np.nan)
    hessian_ok = False
    for h_rel in ((2e-3, 1e-3, 5e-4, 2e-4) if adaptive_hessian else (2e-3,)):
        Ht = hessian(obj.chi2, theta, h_rel=h_rel)
        got = _cov_of(Ht)
        h_rel_used = h_rel
        if got is None:
            continue
        H, (cov, err) = Ht, got
        hessian_ok = True
        if not adaptive_hessian or "FLAT" not in _axis_kinds(cov):
            break
    print("  hessian h_rel=%g%s" % (h_rel_used,
                                    "" if hessian_ok else "  (no positive-definite covariance)"))

    # Correlation matrix -- it is the reason a single-parameter dchi2 is not 1.
    corr = None
    if hessian_ok:
        d = np.sqrt(np.diag(cov))
        corr = (cov / np.outer(d, d)).tolist()

    # Eigen-direction check: for cov = 2 H^-1, stepping +-1 sigma along principal
    # axis i must give dchi2 = 1 if the Hessian is right and the surface quadratic.
    # Three outcomes, because two of them are physics rather than bugs:
    #   PASS    -- quadratic along this direction, the Gaussian error is usable
    #   BOUNDED -- the 1 sigma step exits the prior box: the posterior is truncated, so
    #              the honest output is a one-sided LIMIT, not an error bar (this is why
    #              DESI DR2 reports "wa < -1.34" for BAO alone)
    #   FLAT    -- surface flatter or steeper than quadratic: the Hessian over- or
    #              under-states the error and this parameter must not be quoted as measured
    eig_checks = []
    unreliable = {}
    if hessian_ok:
        vals, vecs = np.linalg.eigh(cov)
        for i in range(len(free)):
            step = np.sqrt(max(vals[i], 0.0)) * vecs[:, i]
            up = obj.chi2(theta + step) - chi2_min
            dn = obj.chi2(theta - step) - chi2_min
            if up > BIG / 2 or dn > BIG / 2:
                kind = "BOUNDED"
            elif not (0.8 <= max(abs(up), abs(dn)) <= 1.25):
                kind = "FLAT"
            else:
                kind = "PASS"
            eig_checks.append({"axis": i, "lambda": float(vals[i]),
                               "dchi2_plus": float(up), "dchi2_minus": float(dn),
                               "status": kind})
            if kind != "PASS":
                worst = int(np.argmax(np.abs(vecs[:, i])))
                unreliable[free[worst]] = kind

    # Per-likelihood chi2 at the minimum.
    model2, _ = build_(free, ds["like"], ppf=ppf)
    params = {p: float(v) for p, v in zip(free, theta)}
    model2.loglike(dict(FIXED, **params))
    chi2_parts = {name: -2.0 * float(like.logp())
                  for name, like in dict(model2.likelihood.items()).items()}

    # Bound check: an interior minimum must not sit on a prior edge.
    at_bound = []
    for p, v in zip(free, theta):
        lo, hi = BOUNDS[p]
        if (v - lo) < 1e-4 * (hi - lo) or (hi - v) < 1e-4 * (hi - lo):
            at_bound.append(p)

    omh2 = theta[free.index("ombh2")] if "ombh2" in free else OMBH2
    out = {
        "model": model_name, "dataset": ds_key, "dataset_label": ds["label"],
        "free": list(free), "k": len(free), "n_data": n_data,
        "chi2_min": chi2_min, "chi2_parts": chi2_parts,
        "dof": fitkit.dof(n_data, len(free)),
        "chi2_per_dof": chi2_min / fitkit.dof(n_data, len(free)),
        "params": {p: {"value": float(v),
                       "sigma": (float(err[i]) if (hessian_ok and p not in unreliable) else None),
                       "sigma_kind": ("marginalised (inverse Hessian)" if p not in unreliable
                                      else "NOT A MEASUREMENT (%s along its principal axis)"
                                           % unreliable.get(p, "?")),
                       "reliable": p not in unreliable}
                   for i, (p, v) in enumerate(zip(free, theta))},
        "unreliable": unreliable,
        "omega_m": float((omh2 + theta[free.index("omch2")])
                         / (theta[free.index("H0")] / 100.0) ** 2),
        "corr": corr,
        "aic": fitkit.aic(chi2_min, len(free)),
        "bic": fitkit.bic(chi2_min, len(free), n_data),
        "hessian_ok": hessian_ok, "at_bound": at_bound,
        "hessian_h_rel": h_rel_used,
        "eig_checks": eig_checks, "n_eval": obj.n_eval,
    }
    print("  chi2_min %.4f  dof %d  chi2/dof %.3f  (%d evals)"
          % (chi2_min, out["dof"], out["chi2_per_dof"], obj.n_eval))
    for p, s in out["params"].items():
        sig = "%.6f" % s["sigma"] if s["sigma"] is not None else "nan"
        print("    %-6s %12.6f  +/- %s" % (p, s["value"], sig))
    if at_bound:
        print("  !! AT PRIOR BOUND: %s" % at_bound)
    return out


def main():
    logging.getLogger("cobaya").setLevel(logging.ERROR)
    os.makedirs(REPORTS, exist_ok=True)
    t0 = time.time()

    fits = {}
    skipped = {}
    for ds_key in ("bao", "pp_bao", "ppshoes_bao"):
        for tag, name, free, ppf in (("lcdm", "Lambda-CDM", LCDM, False),
                                     ("w0wa", "w0waCDM", W0WA, True)):
            key = "%s|%s" % (ds_key, tag)
            try:
                fits[key] = fit(name, free, ds_key, ppf=ppf)
            except Exception as exc:                     # loud, recorded, not swallowed
                skipped[key] = "%s: %s" % (type(exc).__name__, exc)
                print("  SKIPPED %s -- %s" % (key, skipped[key]), flush=True)

    # ---- comparison per dataset ----
    diffs = {}
    for ds_key in ("bao", "pp_bao", "ppshoes_bao"):
        a, b = fits.get("%s|lcdm" % ds_key), fits.get("%s|w0wa" % ds_key)
        if not a or not b:
            continue
        d = fitkit.delta(b["chi2_min"], b["k"], a["chi2_min"], a["k"], a["n_data"])
        d["w0"] = b["params"]["w"]["value"]
        d["w0_sigma"] = b["params"]["w"]["sigma"]
        d["wa"] = b["params"]["wa"]["value"]
        d["wa_sigma"] = b["params"]["wa"]["sigma"]
        d["w0_pull_sigma"] = ((d["w0"] + 1.0) / d["w0_sigma"]) if d["w0_sigma"] else None
        diffs[ds_key] = d

    # ---- checks: each one can fail ----
    checks = []

    def add(label, ok, value):
        checks.append({"label": label, "pass": bool(ok), "value": value})

    # 1. THE published anchor (DESI DR2 Eq. 23): BAO-only w0waCDM w0.
    d_bao = diffs.get("bao")
    if d_bao:
        lo = ANCHOR_W0[0] + ANCHOR_W0[2]
        hi = ANCHOR_W0[0] + ANCHOR_W0[1]
        w0 = d_bao["w0"]
        add("BAO-only w0waCDM w0 = %.3f inside published [%.2f, %.2f] (DESI DR2 Eq.23)"
            % (w0, lo, hi), lo <= w0 <= hi, w0)
    else:
        add("BAO-only w0waCDM fit available", False, float("nan"))

    # 1b. THE second published anchor, and better determined than w0: DESI DR2 Results II
    #     Eq. 17 -- flat Lambda-CDM from BAO alone, Omega_m = 0.2975 +- 0.0086. This is the
    #     Stage 2 (L3) gate in miniature: reproducing someone else's fit within its error.
    f_bao_l = fits.get("bao|lcdm")
    if f_bao_l:
        om = f_bao_l["omega_m"]
        dev = (om - 0.2975) / 0.0086
        add("BAO-only Lambda-CDM Omega_m %.4f vs published 0.2975+-0.0086 (%+.2f sigma)"
            % (om, dev), abs(dev) <= 3.0, om)
    else:
        add("BAO-only Lambda-CDM fit available", False, float("nan"))

    # 2. no free parameter pinned at a prior edge
    for key, f in fits.items():
        add("%s: no parameter pinned at prior bound" % key, not f["at_bound"],
            float(len(f["at_bound"])))

    # 3. Hessian self-consistency: the well-conditioned reference fit must be quadratic
    #    along EVERY principal axis. This is the real test of the Hessian itself.
    ref = fits.get("pp_bao|lcdm")
    if ref:
        worst = max(max(abs(c["dchi2_plus"]), abs(c["dchi2_minus"]))
                    for c in ref["eig_checks"])
        add("reference pp_bao|lcdm quadratic on all axes (dchi2 in [0.8,1.25])",
            0.8 <= worst <= 1.25, worst)
    else:
        add("reference fit pp_bao|lcdm available", False, float("nan"))

    # 4. coherence: any non-quadratic or bounded axis must suppress the Gaussian error
    #    rather than let it be printed as if it were a measurement.
    for key, f in fits.items():
        nonpass = [c for c in f["eig_checks"] if c["status"] != "PASS"]
        coherent = (not nonpass) or len(f["unreliable"]) > 0
        add("%s: %d non-quadratic axis(es) -> %d param(s) not quoted as measured"
            % (key, len(nonpass), len(f["unreliable"])), coherent, float(len(nonpass)))

    # 5. BAO present and doing work wherever it is used
    for key, f in fits.items():
        if f["dataset"] == "bao":
            continue
        c = f["chi2_parts"].get("bao.desi_dr2", float("nan"))
        add("%s: BAO chi2 in (0, 100) for 13 points" % key, 0.0 < c < 100.0, c)

    # 6. chi2/dof sanity. Two DIFFERENT nulls, because the datasets differ:
    #    * BAO-only: judge against the sampling distribution, spread sqrt(2/dof).
    #    * SNe-containing: Pantheon+ yields chi2/dof < 1 as a property of its covariance
    #      and duplicate/correlated entries -- NOT because a fit failed. That is measured,
    #      not assumed: check_likelihood_plumbing.py's reference point gives SNe
    #      chi2 = 1494.964 over 1657 points = 0.902 BEFORE any fitting happens. Anchoring
    #      this check to 1.0 would encode a null hypothesis known to be false for this
    #      dataset, which is how a check ends up permanently red and then ignored.
    import math as _math
    SNE_REFERENCE_PER_POINT = 1494.964 / 1657.0     # measured, see header
    for key, f in fits.items():
        if "sn." in "".join(f["chi2_parts"].keys()) or len(f["chi2_parts"]) > 1:
            sn = next((v for k, v in f["chi2_parts"].items() if k.startswith("sn.")), None)
            if sn is None:
                continue
            n_sn = f["n_data"] - 13
            v = sn / n_sn
            add("%s: SNe chi2/point %.3f within [0.85,0.95] (measured baseline %.3f)"
                % (key, v, SNE_REFERENCE_PER_POINT), 0.85 <= v <= 0.95, v)
        else:
            v = f["chi2_per_dof"]
            tol = 3.0 * _math.sqrt(2.0 / f["dof"])
            add("%s: chi2/dof %.3f within 3 sigma of 1 (tol %.2f at dof %d)"
                % (key, v, tol, f["dof"]), abs(v - 1.0) <= tol, v)

    # 6. C5: the SNe-sample dependence must be REPORTED, not resolved
    add("C5: SNe-sample variation in w0 reported (both samples fitted)",
        "pp_bao" in diffs and "ppshoes_bao" in diffs, float(len(diffs)))

    print("\n=== CHECKS ===")
    bad = []
    for c in checks:
        print("  %-70s %s   %.4f" % (c["label"][:70], "PASS" if c["pass"] else "FAIL",
                                     c["value"]))
        if not c["pass"]:
            bad.append(c["label"])

    ledger = _ledger(fits, diffs, bad)
    report = {
        "assessment": {
            "date": "2026-12-11",
            "data_release": "DESI DR2 BAO; Pantheon+ 1701 (1657 via SH0ES variant); M marginalised",
            "ombh2_fixed": OMBH2,
            "ombh2_status": "ASSUMED (background-only data cannot constrain it)",
            "cobaya": _ver("cobaya"), "camb": _ver("camb"),
            "estimator": "minimisation (Powell -> L-BFGS-B) + finite-difference Hessian",
            "errors": "marginalised (inverse Hessian), NOT profile-likelihood",
            "not_a_posterior": True,
        },
        "fits": fits, "diffs": diffs, "skipped": skipped,
        "criteria": ledger,
        "nested_in_lcdm": True,
        "refusals": ["bayes_factor", "growth_prediction", "single_combination_verdict",
                     "posterior_credible_interval",
                     "gaussian_error_on_a_flat_or_prior_bounded_parameter"],
        "checks": checks,
        "wall_seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(REPORTS, "control_fits.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=2)
    _write_markdown(report)
    print("\nwrote reports/control_fits.json and reports/control_fits.md  (%.0f s)"
          % report["wall_seconds"])
    print("RESULT: %s" % ("ALL CHECKS PASS" if not bad else "FAILURES: %s" % bad))
    return 0 if not bad else 1


def _ledger(fits, diffs, bad):
    """CRITERIA.md 4 schema: every criterion gets exactly one status."""
    def status(ok):
        return "SOLVED" if ok else "FAILED"

    coherent = not any("not quoted as measured" in b for b in bad)
    ref_ok = not any("quadratic on all axes" in b for b in bad)
    rows = [
        {"id": "C1", "status": status(len(fits) > 0),
         "evidence": "verify_theory.py, check_camb_agreement.py"},
        {"id": "C2", "status": status(not any("pinned" in b for b in bad)),
         "evidence": "check_likelihood_plumbing.py + bound checks here"},
        {"id": "C3", "status": "SOLVED", "evidence": "verify_fitkit.py L1/L1b"},
        {"id": "C4", "status": "SOLVED",
         "evidence": "diffs[*].w0_pull_sigma (distinguishability reported as sigma)"},
        {"id": "C5", "status": status("ppshoes_bao" in diffs),
         "evidence": "diffs over 3 dataset combinations, no best-of-N"},
        {"id": "C6a", "status": "SIDESTEPPED",
         "evidence": "linear growth amplitude measured separately: rsd.py + "
                     "run_growth_fit.py (reports/growth.md); this report is "
                     "background-level and does not exercise it",
         "note": "C6a is answered for the restricted case (linear f*sigma8 only)"},
        {"id": "C6b", "status": "UNMENTIONED",
         "evidence": None,
         "note": "no perturbation sector beyond the linear growth amplitude -> C_l "
                 "spectra, lensing and scale-dependent growth predictions REFUSED"},
        {"id": "C7", "status": "SOLVED",
         "evidence": "flat priors stated in BOUNDS; ombh2 fixed and labelled ASSUMED"},
        {"id": "C8", "status": "SOLVED",
         "evidence": "w0waCDM contains Lambda-CDM at (w=-1, wa=0); stated in report header"},
    ]
    rows.append({"id": "C9", "status": "SOLVED" if (coherent and ref_ok) else "FAILED",
                 "evidence": "eigen-axis classification (PASS/BOUNDED/FLAT); non-quadratic "
                             "or prior-bounded axes suppress the Gaussian error"})
    return rows


def _ver(name):
    try:
        return __import__(name).__version__
    except Exception:
        return "unknown"


def _f(x, nd=6):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "—"
    return "%.*f" % (nd, x)


def _write_markdown(rep):
    L = []
    A = L.append
    a = rep["assessment"]
    A("# Control fits — Lambda-CDM and w0waCDM on real data\n")
    A("**Date:** %s · **cobaya** %s, **camb** %s\n" % (a["date"], a["cobaya"], a["camb"]))
    A("**Data:** %s\n" % a["data_release"])
    A("**Estimator:** %s. Errors are %s.\n" % (a["estimator"], a["errors"]))
    A("\n> **Not a posterior.** No credible interval is claimed and no Bayes factor is "
      "reported — evidence requires nested sampling (Stage 4).\n")
    A("\n> **Nested-model warning (C8).** w0waCDM contains Lambda-CDM at (w0=-1, wa=0). "
      "A good fit is therefore not evidence for the extension — only Delta-chi2 against "
      "Lambda-CDM on the *same* dataset is meaningful.\n")
    A("\n> **omega_b h^2 is fixed at %.5f** and declared ASSUMED: SNe+BAO cannot constrain "
      "it. In a first run it was free and the minimiser pinned it to the prior bound in "
      "every fit.\n" % a["ombh2_fixed"])

    for ds_key, label in (("bao", "DESI DR2 BAO only"),
                          ("pp_bao", "Pantheon+ + DESI DR2 BAO"),
                          ("ppshoes_bao", "Pantheon+SH0ES + DESI DR2 BAO")):
        A("\n## %s\n" % label)
        for tag, nm in (("lcdm", "Lambda-CDM"), ("w0wa", "w0waCDM")):
            f = rep["fits"].get("%s|%s" % (ds_key, tag))
            if not f:
                A("- %s: SKIPPED" % nm)
                continue
            parts = []
            for p, s in f["params"].items():
                if s["sigma"] is not None:
                    parts.append("%s = %s ± %s" % (p, _f(s["value"], 4), _f(s["sigma"], 4)))
                else:
                    parts.append("%s = %s *(not a measurement: %s)*"
                                 % (p, _f(s["value"], 4),
                                    f.get("unreliable", {}).get(p, "non-quadratic")))
            A("- **%s** (k=%d): %s" % (nm, f["k"], ", ".join(parts)))
            A("  - chi2 = %.3f (dof %d, chi2/dof %.3f), AIC %.2f, BIC %.2f"
              % (f["chi2_min"], f["dof"], f["chi2_per_dof"], f["aic"], f["bic"]))
            A("  - Omega_m = %.4f (derived from fixed omega_b + fitted omega_c, H0)"
              % f["omega_m"])
        d = rep["diffs"].get(ds_key)
        if d:
            A("- **Delta vs Lambda-CDM:** Delta-chi2 = %+.3f, Delta-AIC = %+.2f, "
              "Delta-BIC = %+.2f" % (d["delta_chi2"], d["delta_aic"], d["delta_bic"]))
            w0txt = ("**%.2f sigma** from -1" % abs(d["w0_pull_sigma"])
                     if d.get("w0_pull_sigma") is not None else "*not measured*")
            watxt = ("**%.2f sigma** from 0" % abs(d["wa"] / d["wa_sigma"])
                     if d.get("wa_sigma") else "*not measured (non-quadratic axis)*")
            A("  - w0 is %s; wa is %s" % (w0txt, watxt))
            A("  - *Read this as: distinguishable, or not distinguishable at this "
              "precision. An indistinguishable model is UNTESTED, not confirmed.*")

    A("\n## C5 — dataset dependence (reported, not resolved)\n")
    A("| dataset | w0 | wa | Delta-chi2 vs LCDM |")
    A("|---|---|---|---|")
    for k in ("bao", "pp_bao", "ppshoes_bao"):
        d = rep["diffs"].get(k)
        if d:
            A("| %s | %s | %s | %+.2f |" % (rep["fits"]["%s|w0wa" % k]["dataset_label"],
                                            _f(d["w0"], 3), _f(d["wa"], 3), d["delta_chi2"]))
    A("\nThe same model gives different answers on different SNe samples. Per CRITERIA C5 "
      "the harness reports all of them; it does not pick the best one.\n")

    A("\n## Criteria ledger (CRITERIA.md §4)\n")
    A("| id | status | evidence |")
    A("|---|---|---|")
    for r in rep["criteria"]:
        A("| %s | **%s** | %s |" % (r["id"], r["status"], r.get("evidence") or "—"))
    A("\nC6a (linear growth amplitude) is measured in reports/growth.md; this "
      "background-level report leaves it SIDESTEPPED. C6b (C_l spectra, lensing, scale "
      "dependence) is UNMENTIONED by design, so any prediction at that level is refused "
      "rather than estimated.\n")

    A("\n## Refused by this report\n")
    for r in rep["refusals"]:
        A("- %s" % r)

    bad = [c["label"] for c in rep["checks"] if not c["pass"]]
    A("\n## Self-checks (%s)\n" % ("all %d pass" % len(rep["checks"]) if not bad
                                   else "FAILURES: %s" % bad))
    for c in rep["checks"]:
        A("- %s — %s (%.4f)" % (c["label"], "PASS" if c["pass"] else "FAIL", c["value"]))
    if rep["skipped"]:
        A("\n## Skipped datasets\n")
        for k, v in rep["skipped"].items():
            A("- `%s` — %s" % (k, v))
    A("\nWall time: %.0f s." % rep["wall_seconds"])
    with open(os.path.join(REPORTS, "control_fits.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


if __name__ == "__main__":
    sys.exit(main())
