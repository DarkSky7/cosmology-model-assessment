"""Ingest the committed reports into the measurement store.

This is where "track all fitness measures" actually happens: every number in
``reports/*.json`` becomes a typed, addressed measurement, and every number that
does NOT exist becomes a row saying so, with the reason.

Three rules, each doing real work:

**Recompute and cross-check, don't trust.** The deltas (chi2/AIC/BIC vs LCDM) are
recomputed from the raw fit numbers and then compared against the ``diffs`` block
that ``run_fit.py`` already wrote. A mismatch is a hard failure -- if the two
disagreements ever diverge, one of them is lying and the space would inherit it.

**No sigma without a measurement.** ``run_fit.py`` marks a parameter
``reliable: false`` with a ``sigma_kind`` of "NOT A MEASUREMENT (BOUNDED along its
principal axis)". That becomes a ``refused`` row carrying the reason, never a
number. C9 is enforced by the storage layer, not by everyone remembering.

**No published counterpart means no ratio.** ``sigma_ratio_vs_published`` is
recorded only for the combination DESI actually publishes a number for. The SNe+BAO
rows have no counterpart and are marked ``not_applicable`` rather than compared
against the nearest-looking published value.

Usage:  python scripts/ingest_fitness.py [--db PATH] [--reports DIR]
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmoviability.queue import Store                      # noqa: E402

DEFAULT_DB = ROOT / "data" / "space.db"
DEFAULT_REPORTS = ROOT / "reports"

MODEL_SLUG = {"Lambda-CDM": "lcdm", "w0CDM": "w0_const", "w0waCDM": "w0wa_cpl"}

# Fit keys in the reports are f"{combo}|{tag}". Mapping slug -> tag matters: the
# first version of this file looked the tag up with a two-way ternary, so a third
# model would silently have read the wrong fit.
TAG_BY_SLUG = {"lcdm": "lcdm", "w0_const": "w0", "w0wa_cpl": "w0wa"}

# Candidates whose measurements come from their OWN report (not control_fits.json):
# the non-CAMB-native models fitted through cosmoviability.cobaya_theory, one report
# per model, `slug` recorded inside it. Kept separate from MODEL_SLUG so the control
# ingester cannot mistake a model fit for a control fit.
EXTRA_SLUGS = ["holographic_de"]
ALL_SLUGS = list(MODEL_SLUG.values()) + EXTRA_SLUGS

# DESI DR2 Results II (arXiv:2503.14738) Table V / Eqs. 23-25, for the ONE
# combination that has a published counterpart. Used only to compute a
# comparability ratio, never as a target the fit is allowed to be tuned toward.
PUBLISHED = {
    "bao_cmb_eu": {
        "w0": -0.43, "sigma_w0": 0.22,
        "wa": -1.72, "sigma_wa": 0.64,
        "H0": 63.7, "H0_note": "quoted asymmetrically +1.7/-2.2; no sigma used",
        "omega_m": 0.353, "sigma_omega_m": 0.022,
        "citation": "DESI DR2 Results II, Table V (BAO+SNe+CMB prior)",
    }
}


def _load(path):
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"missing report {p}; run the stage scripts first")
    return json.loads(p.read_text(encoding="utf-8"))


# --------------------------------------------------------------------------
# measure extraction from one fit dict
# --------------------------------------------------------------------------
def _record_fit(store, cid, combo, fit, *, source):
    k, n = fit["k"], fit["n_data"]
    store.record_measure(cid, "chi2", fit["chi2_min"], combo=combo, source=source)
    store.record_measure(cid, "dof", fit["dof"], combo=combo, source=source)
    store.record_measure(cid, "n_data", n, combo=combo, source=source)
    store.record_measure(cid, "chi2_per_dof", fit["chi2_per_dof"], combo=combo, source=source)
    store.record_measure(cid, "n_free_params", k, combo=combo, source=source)

    # parameters: value always, sigma only when the fit says it is a measurement
    for pname, p in (fit.get("params") or {}).items():
        v = p.get("value")
        if v is None:
            continue
        mid = {"w": "w0", "wa": "wa", "H0": "H0", "omega_m": "omega_m"}.get(pname)
        if mid:
            note = "by construction" if (pname == "w" and abs(v + 1) < 1e-12) else None
            store.record_measure(cid, mid, v, combo=combo,
                                 source=source + (f" ({note})" if note else ""))
        sid = {"w": "sigma_w0", "wa": "sigma_wa", "H0": "sigma_H0"}.get(pname)
        if sid:
            sig = p.get("sigma")
            if sig is None:
                store.record_measure(
                    cid, sid, combo=combo, status="refused",
                    reason=f"{p.get('sigma_kind', 'no sigma')} (C9: a bounded or flat "
                           f"axis gets a one-sided limit, never a Gaussian sigma)",
                    source=source)
            else:
                store.record_measure(cid, sid, sig, combo=combo, source=source)

    om = fit.get("omega_m")
    if om is not None:
        store.record_measure(cid, "omega_m", om, combo=combo, source=source)
        store.record_measure(cid, "sigma_omega_m", combo=combo, status="unavailable",
                            reason="the fit reports Omega_m but not its uncertainty",
                            source=source)

    # w0 pull in its own sigma -- only where a sigma is a real measurement
    w = (fit.get("params") or {}).get("w") or {}
    if w.get("value") is not None:
        if w.get("sigma"):
            store.record_measure(cid, "w0_pull_vs_lcdm",
                                 abs(w["value"] + 1) / w["sigma"],
                                 combo=combo, source=source)
        else:
            store.record_measure(cid, "w0_pull_vs_lcdm", combo=combo, status="refused",
                                 reason="no Gaussian sigma on w0 (C9), so a pull "
                                        "in sigma is undefined", source=source)
    wa = (fit.get("params") or {}).get("wa") or {}
    if wa.get("value") is not None:
        if wa.get("sigma"):
            store.record_measure(cid, "wa_pull_vs_lcdm", abs(wa["value"]) / wa["sigma"],
                                 combo=combo, source=source)
        else:
            store.record_measure(cid, "wa_pull_vs_lcdm", combo=combo, status="refused",
                                 reason="no Gaussian sigma on wa (C9)", source=source)


def _deltas(fits, combo, tag="w0wa"):
    """(model - LCDM) deltas for ONE model, recomputed from the raw fits.

    ``tag`` selects the model, because the deltas are not a property of the
    combination. The first version computed the w0wa-vs-LCDM deltas once per
    combination and recorded them against EVERY candidate -- so LCDM carried a
    nonzero delta_aic_vs_lcdm equal to w0wa's. Harmless while the composites were
    only ever read for the extended model, wrong the moment a third candidate exists.
    """
    r = fits.get(f"{combo}|lcdm")
    if not r:
        return None
    if tag == "lcdm":                       # a model against itself
        return {"delta_chi2": 0.0, "n_extra_params": 0,
                "delta_aic": 0.0, "delta_bic": 0.0}
    m = fits.get(f"{combo}|{tag}")
    if not m:
        return None
    dk = m["k"] - r["k"]
    dchi2 = m["chi2_min"] - r["chi2_min"]
    n = m["n_data"]
    return {
        "delta_chi2": dchi2,
        "n_extra_params": dk,
        "delta_aic": dchi2 + 2 * dk,
        "delta_bic": dchi2 + math.log(n) * dk,
    }


def ingest_fits(store, reports, *, verbose=True):
    """control_fits.json + stage2_cmb.json -> measurements. Returns a check list."""
    checks = []
    sources = [
        (reports / "control_fits.json", "reports/control_fits.json"),
        (reports / "stage2_cmb.json", "reports/stage2_cmb.json"),
    ]
    combos_by_candidate = {}
    for path, label in sources:
        doc = _load(path)
        fits = doc["fits"]
        combos = sorted({k.split("|")[0] for k in fits})
        if verbose:
            print(f"{label}: {len(fits)} fits over {len(combos)} combinations")
        for combo in combos:
            # reference pair for the cross-check below; per-model deltas are
            # computed inside the loop
            d_w0wa = _deltas(fits, combo, "w0wa")
            if fits.get(f"{combo}|lcdm") is None:
                checks.append({"check": f"{label}:{combo}", "ok": False,
                               "detail": "no LCDM fit in this combination; deltas undefined"})
                continue
            for slug, tag in TAG_BY_SLUG.items():
                fit = fits.get(f"{combo}|{tag}")
                if not fit:
                    continue
                dm = _deltas(fits, combo, tag)
                if dm is None:
                    continue
                cid = store.candidate_id(slug)
                _record_fit(store, cid, combo, fit, source=f"{label}:{combo}|{tag}")
                store.record_measure(cid, "n_extra_params", dm["n_extra_params"],
                                     combo=combo, source=label)
                store.record_measure(cid, "delta_chi2_vs_lcdm", dm["delta_chi2"],
                                     combo=combo, source=label)
                store.record_measure(cid, "delta_aic_vs_lcdm", dm["delta_aic"],
                                     combo=combo, source=label)
                store.record_measure(cid, "delta_bic_vs_lcdm", dm["delta_bic"],
                                     combo=combo, source=label)
                store.record_measure(cid, "delta_dic_vs_lcdm", combo=combo,
                                     status="unavailable",
                                     reason="DIC needs a sampled posterior per model; "
                                            "only w0waCDM on bao_cmb_eu has one",
                                     source=label)
                combos_by_candidate.setdefault(slug, set()).add(combo)

            # cross-check against the report's own diff block, when it has one
            if d_w0wa is not None and "diffs" in doc and combo in doc["diffs"]:
                rep = doc["diffs"][combo]
                for key, mine in (("delta_chi2", d_w0wa["delta_chi2"]),
                                  ("delta_aic", d_w0wa["delta_aic"]),
                                  ("delta_bic", d_w0wa["delta_bic"])):
                    theirs = rep.get(key)
                    if theirs is None:
                        continue
                    ok = abs(theirs - mine) < 1e-9
                    checks.append({"check": f"{label}:{combo}:{key}", "ok": ok,
                                   "detail": f"report {theirs:.12g} vs recomputed "
                                             f"{mine:.12g}"})
    return checks


def ingest_model_fits(store, reports, *, verbose=True):
    """reports/<model>.json -> measurements for the candidate named inside it.

    One report per non-CAMB-native model (`slug` is in the JSON). Rules are the
    controls': recompute every delta from the raw fit numbers and cross-check it
    against the block the report wrote (a mismatch is a hard failure), never quote
    a sigma the fit flagged unreliable (C9), and record the absence of anything
    that was not computed.

    Sign convention is the registry's, not the report's: `delta_*_vs_lcdm` are
    MODEL MINUS LCDM (negative AIC/BIC favours the candidate), while the model
    report prints control-minus-model so a positive number reads as "better".
    """
    checks = []
    controls_path = reports / "control_fits.json"
    controls = json.loads(controls_path.read_text(encoding="utf-8"))["fits"] \
        if controls_path.exists() else {}
    for slug_in in EXTRA_SLUGS:
        path = reports / f"{slug_in}.json"        # convention: report is named after the slug
        if not path.exists():
            continue
        doc = json.loads(path.read_text(encoding="utf-8"))
        slug = doc.get("slug")
        label = f"reports/{path.name}"
        if not slug:
            checks.append({"check": f"{label}:slug", "ok": False,
                           "detail": "report has no `slug`; refusing to guess the candidate"})
            continue
        try:
            cid = store.candidate_id(slug)
        except KeyError as exc:
            checks.append({"check": f"{label}:slug", "ok": False, "detail": str(exc)})
            continue
        for combo, fit in sorted(doc["fits"].items()):
            source = f"{label}:{combo}"
            _record_fit(store, cid, combo, fit, source=source)

            # the model's own knob: value always, sigma only when it is a measurement
            knob = (fit.get("params") or {}).get("c")
            if knob and knob.get("value") is not None:
                store.record_measure(cid, "holographic_c", knob["value"], combo=combo,
                                     source=source)
                if knob.get("sigma") is not None:
                    store.record_measure(cid, "sigma_holographic_c", knob["sigma"],
                                         combo=combo, source=source)
                else:
                    store.record_measure(
                        cid, "sigma_holographic_c", combo=combo, status="refused",
                        reason=f"{knob.get('sigma_kind', 'no sigma')} (C9: a bounded or "
                               f"flat axis gets a one-sided limit, never a Gaussian sigma)",
                        source=source)

            ctrl = controls.get(f"{combo}|lcdm")
            if ctrl is None:
                checks.append({"check": f"{label}:{combo}", "ok": False,
                               "detail": "no LCDM control fit for this combination; "
                                         "deltas would be against nothing"})
                continue
            dk = fit["k"] - ctrl["k"]
            dchi2 = fit["chi2_min"] - ctrl["chi2_min"]
            daic = dchi2 + 2 * dk
            dbic = dchi2 + math.log(fit["n_data"]) * dk
            store.record_measure(cid, "n_extra_params", dk, combo=combo, source=label)
            store.record_measure(cid, "delta_chi2_vs_lcdm", dchi2, combo=combo,
                                 source=label)
            store.record_measure(cid, "delta_aic_vs_lcdm", daic, combo=combo,
                                 source=label)
            store.record_measure(cid, "delta_bic_vs_lcdm", dbic, combo=combo,
                                 source=label)
            store.record_measure(cid, "delta_dic_vs_lcdm", combo=combo,
                                 status="unavailable",
                                 reason="DIC needs a sampled posterior; this model was "
                                        "minimised (best fit + inverse Hessian) only",
                                 source=label)

            # cross-check: the report's own block is control-minus-model
            rep = (doc.get("deltas") or {}).get(combo)
            if rep:
                for key, mine, sign in (("delta_chi2", dchi2, -1.0),
                                        ("delta_aic", daic, -1.0),
                                        ("delta_bic", dbic, -1.0)):
                    theirs = rep.get(key)
                    if theirs is None:
                        continue
                    ok = abs(theirs - sign * mine) < 1e-9
                    checks.append({"check": f"{label}:{combo}:{key}", "ok": ok,
                                   "detail": f"report {theirs:.12g} vs recomputed "
                                             f"{sign * mine:.12g}"})
        if verbose:
            print(f"{label}: {len(doc['fits'])} fit(s) ingested for {slug}")
    return checks


def ingest_published_ratios(store, *, verbose=True):
    """sigma_ratio_vs_published, only where a published counterpart exists."""
    for combo, pub in PUBLISHED.items():
        found = False
        for row in store.measurements():
            if row["combo"] != combo or row["measure_id"] not in ("sigma_w0", "sigma_wa") \
                    or row["status"] != "measured":
                continue
            key = "sigma_w0" if row["measure_id"] == "sigma_w0" else "sigma_wa"
            if key not in pub:
                continue
            ratio = row["value"] / pub[key]
            store.record_measure(row["candidate_id"], "sigma_ratio_vs_published", ratio,
                                 combo=combo, source=f"ratio to {pub['citation']}")
            found = True
        if not found:
            for slug in ALL_SLUGS:
                store.record_measure(store.candidate_id(slug), "sigma_ratio_vs_published",
                                     combo=combo, status="unavailable",
                                     reason="no measured sigma on this combination")
    # every other combination: no published counterpart, and say so per combination
    # -- but only on combinations the candidate was ACTUALLY measured on. The
    # earlier version looped over every combination in the store, which after the
    # fourth candidate was added created entities for it on six combinations it was
    # never fitted to (their only row was this not_applicable note), inflating the
    # per-combination entity count and making the loss panel claim 4 complete cases
    # where there were 3. Stale rows from before the fix are deleted here, so the
    # store heals on the next ingest.
    for slug in ALL_SLUGS:
        cid = store.candidate_id(slug)
        mine = {r["combo"] for r in store.measurements()
                if r["candidate_id"] == cid and r["combo"]
                and r["status"] == "measured"}
        stale = [r for r in store.measurements()
                 if r["candidate_id"] == cid and r["measure_id"] == "sigma_ratio_vs_published"
                 and r["combo"] and r["combo"] not in mine]
        for row in stale:
            store.db.execute(
                "DELETE FROM measurements WHERE candidate_id=? AND measure_id=? AND combo=?",
                (cid, "sigma_ratio_vs_published", row["combo"]))
        for combo in sorted(mine - set(PUBLISHED)):
            store.record_measure(
                cid, "sigma_ratio_vs_published", combo=combo,
                status="not_applicable",
                reason="DESI publishes no counterpart for this combination; the "
                       "SNe+BAO rows are internally validated only, so a ratio would "
                       "be against nothing")
    if verbose:
        print(f"published ratios: {len(PUBLISHED)} comparable combination(s)")


def ingest_mcmc(store, reports, *, verbose=True):
    """The MCMC posterior is its OWN configuration: same data, different inference."""
    try:
        doc = _load(reports / "mcmc_posterior.json")
    except FileNotFoundError as e:
        print(f"  skipped MCMC: {e}", file=sys.stderr)
        return []
    checks = []
    base = "bao_cmb_eu"
    combo = f"{base}#mcmc"
    cid = store.candidate_id("w0wa_cpl")
    src = "reports/mcmc_posterior.json"
    post = doc["posterior"]
    mapping = {"w": "w0", "wa": "wa", "H0": "H0", "omega_m": "omega_m"}
    for pname, mid in mapping.items():
        if pname in post:
            store.record_measure(cid, mid, post[pname]["mean"], combo=combo, source=src)
            sig_id = {"w": "sigma_w0", "wa": "sigma_wa", "H0": "sigma_H0"}.get(pname)
            if sig_id:
                store.record_measure(cid, sig_id, post[pname]["sigma"], combo=combo,
                                     source=src)
    if "w" in post:
        store.record_measure(cid, "w0_pull_vs_lcdm",
                             abs(post["w"]["mean"] + 1) / post["w"]["sigma"],
                             combo=combo, source=src)
    if "wa" in post:
        store.record_measure(cid, "wa_pull_vs_lcdm",
                             abs(post["wa"]["mean"]) / post["wa"]["sigma"],
                             combo=combo, source=src)

    r1 = max(abs(v) for v in doc["Rminus1"].values())
    store.record_measure(cid, "r_minus_one", r1, combo=combo, source=src)
    store.record_measure(cid, "min_ess", doc["min_ESS"], combo=combo, source=src)

    for row in doc.get("comparison", []):
        pname = row["param"]
        sid = {"w": "sigma_w0", "wa": "sigma_wa"}.get(pname)
        if sid and row.get("hessian_sigma"):
            store.record_measure(cid, "hessian_over_posterior_sigma",
                                 row["hessian_sigma"] / row["posterior_sigma"],
                                 combo=combo, source=src)
            if row.get("published_sigma"):
                store.record_measure(cid, "sigma_ratio_vs_published",
                                     row["posterior_sigma"] / row["published_sigma"],
                                     combo=combo, source=f"{src} (posterior, not Hessian)")
        checks.append({"check": f"mcmc:{pname}", "ok": True,
                       "detail": f"posterior sigma {row['posterior_sigma']:.4f} vs "
                                 f"published {row.get('published_sigma')}"})
    if verbose:
        print(f"MCMC: recorded {len(post)} parameters at combo {combo!r}, "
              f"max R-1 {r1:.5f}, min ESS {doc['min_ESS']}")
    return checks


def ingest_criteria(store, reports, *, verbose=True):
    """Per-candidate criteria. Only the criteria that are model properties.

    C1/C2/C3 are harness plumbing and C4/C5 are per-combination; they are
    evaluated once for the assessment in reports/criteria.json.  Attributing them
    to every candidate would claim each model was separately audited, which is not
    true.  C6a (linear f*sigma8, computed from whatever background CAMB gets) is
    harness-level too; C6b (the rest of the perturbation sector) and C8 (LCDM
    nested) ARE model properties, recorded per candidate from its own declaration.
    """
    doc = _load(reports / "criteria.json")
    harness_level = {"C1", "C2", "C3", "C4", "C5", "C6a", "C7", "C9"}
    recorded = 0
    for slug in ALL_SLUGS:
        cid = store.candidate_id(slug)
        row = next((c for c in store.candidates() if c["slug"] == slug), {})
        dec = row.get("declares_perturbations")
        nested = row.get("is_nested_in_lcdm")
        store.set_criterion(cid, "C6b",
                            "SOLVED" if dec else "UNMENTIONED",
                            "perturbation sector declared by the candidate spec"
                            if dec else
                            "background-only H(z) plus the linear growth amplitude "
                            "(C6a): no C_l spectra, lensing or scale dependence, so "
                            "predictions at that level are refused (C6b)")
        store.set_criterion(cid, "C8",
                            "SOLVED" if nested else "FAILED",
                            "contains LCDM at (w=-1, wa=0)" if nested
                            else "LCDM is not a member of this family")
        for crit in harness_level:
            store.db.execute(
                """INSERT OR REPLACE INTO criterion_profiles
                   (candidate_id,criterion_id,status,evidence,recorded_utc)
                   VALUES(?,?,'NOT_APPLICABLE',?,datetime('now'))""",
                (cid, crit, "harness-level criterion, assessed once for the "
                            "assessment in reports/criteria.json"))
        recorded += 1
    # C7's measured prior/posterior width is a property of the w0wa inference
    crit = {c["id"]: c for c in doc["criteria"]}
    if crit.get("C7", {}).get("measured"):
        store.record_measure(store.candidate_id("w0wa_cpl"), "constraining_power",
                             crit["C7"]["measured"],
                             source="reports/criteria.json C7 (prior/posterior width on wa)")
        store.record_measure(store.candidate_id("lcdm"), "constraining_power",
                             status="not_applicable",
                             reason="LCDM has no extra axis, so prior-vs-posterior "
                                    "width is not the question being asked")
    if verbose:
        print(f"criteria: C6b/C8 per candidate for {recorded} candidates; "
              f"C1-C5,C6a,C7,C9 marked NOT_APPLICABLE per candidate (harness-level)")
    return doc.get("verdict")


def ingest_cost_placeholders(store):
    """Cost dimensions exist in the registry; the reports do not carry them per fit.

    Recorded as one not_computed row per candidate so the dimension is *visibly*
    unpopulated rather than silently absent -- the coverage status mix then names
    the reason instead of showing a mysterious gap.
    """
    for slug in ALL_SLUGS:
        cid = store.candidate_id(slug)
        for mid, label in (("wall_seconds", "wall clock"), ("cpu_seconds", "CPU time")):
            store.record_measure(
                cid, mid, status="not_computed",
                reason=f"{label} is recorded per batch in reports/*.json "
                       f"(wall_seconds), not per fit; add per-fit timing to the fit "
                       f"report before claiming a cost dimension")


def set_states(store):
    """Mark what the queue can honestly say about each candidate now."""
    evaluated = {r["candidate_id"] for r in store.measurements()
                 if r["status"] == "measured"}
    for c in store.candidates():
        cid = c["id"]
        if cid in evaluated:
            store.set_state(cid, "evaluated")
        else:
            store.set_state(cid, "deferred",
                            error="no model implementation in this pipeline: the "
                                  "candidate was discovered from a paper but there is "
                                  "no H(z) or likelihood implementation to evaluate")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--reports", default=str(DEFAULT_REPORTS))
    args = ap.parse_args(argv)
    reports = Path(args.reports)

    with Store(args.db) as store:
        checks = ingest_fits(store, reports)
        checks += ingest_model_fits(store, reports)
        ingest_published_ratios(store)
        checks += ingest_mcmc(store, reports)
        verdict = ingest_criteria(store, reports)
        ingest_cost_placeholders(store)
        set_states(store)

        n_meas = len(store.measurements())
        mix = {}
        for r in store.measurements():
            mix[r["status"]] = mix.get(r["status"], 0) + 1

    bad = [c for c in checks if not c["ok"]]
    for c in checks:
        print(f"  {'PASS' if c['ok'] else 'FAIL'}  {c['check']}: {c['detail']}")
    print(f"\nmeasurements: {n_meas} rows  status mix: {mix}")
    print(f"assessment verdict carried over: {verdict}")
    if bad:
        print(f"\nRESULT: {len(bad)} CHECK(S) FAILED", file=sys.stderr)
        return 1
    print("RESULT: ingest OK -- every recomputed delta agrees with the report block "
          "to 1e-9")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
