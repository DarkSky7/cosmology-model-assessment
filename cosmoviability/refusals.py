"""Stage 3 -- the refusal layer, as code rather than prose.

`docs/CRITERIA.md` specifies what an assessment must say and must never say. Prose
cannot enforce prose, so this module makes the spec executable:

  CRITERIA   the closed set of criteria (C1-C9), each with the question and the
             instrument that measures it;
  STATUSES   the adopted classification vocabulary;
  VERDICTS   the closed set a verdict may be drawn from -- free text is not a verdict;
  REFUSALS   the closed set of things this tool refuses to conclude, each with the
             reason, so a report can quote the reason rather than assert a mood;
  validate_ledger(ledger)     -> list of violations of CRITERIA.md sections 4-5
  scan_report_text(text)      -> list of violations in a human-readable report
  build_ledger(...)           -> a conforming ledger from measured results

Two deliberate design choices:

1. **Every rule returns a violation, never a boolean.** A validator that can only
   say "invalid" cannot tell you which sentence was wrong.
2. **The validator is tested against deliberately bad input** (`tests/test_refusals.py`),
   including mutations of our own real ledger. A validator that has only ever seen
   valid data is decoration.

C6 is the load-bearing row, and since 2026-12-15 it is split in two (a deliberate,
tested spec change -- see ROADMAP "Stage 5b"):

  C6a  the linear growth amplitude (f*sigma8): now measured for any model whose
       background goes through CAMB (`rsd.py`, `run_growth_fit.py`), so it is a
       SOLVED row with a number and a script behind it;
  C6b  the full perturbation sector (C_l spectra, lensing, scale dependence):
       still UNMENTIONED by design. It is the row that still forces the verdict
       to `no_verdict_criterion_unmentioned`, per section 5.

Measuring C6a does not close C6b, and the ledger says so rather than rounding up.
"""

import re

# --------------------------------------------------------------------------
# Section 1 of CRITERIA.md -- the criteria. C9 is the eigen-axis classification
# introduced with the Stage 1b fits; it was missing from the spec table and is
# added here so spec and implementation agree (drift is itself an audit finding).
# --------------------------------------------------------------------------
CRITERIA = {
    "C1": {"question": "Is the model background faithful to a Boltzmann code?",
           "instrument": "check_camb_agreement.py, verify_theory.py"},
    "C2": {"question": "Is the data plumbing actually wired?",
           "instrument": "check_likelihood_plumbing.py"},
    "C3": {"question": "Is the estimator unbiased and correctly normalised?",
           "instrument": "verify_fitkit.py (L1/L1b)"},
    "C4": {"question": "Do the data distinguish the extra parameter from its LCDM value?",
           "instrument": "run_fit.py / run_cmb_fits.py (pull in sigma)"},
    "C5": {"question": "Does the verdict survive swapping datasets?",
           "instrument": "every combination reported, no best-of-N"},
    "C6a": {"question": "Is the linear growth amplitude (f sigma8) predicted and measured?",
            "instrument": "rsd.py, verify_growth.py, run_growth_fit.py (CAMB growth on "
                          "the model's own background)"},
    "C6b": {"question": "Is the full perturbation sector (C_l spectra, lensing, scale "
                        "dependence) specified?",
            "instrument": "model spec (declared perturbation sector)"},
    "C7": {"question": "Is the posterior prior-dominated?",
           "instrument": "prior width vs posterior width"},
    "C8": {"question": "Is LCDM a member of the candidate family?",
           "instrument": "model spec"},
    "C9": {"question": "Is every quoted sigma a real measurement (quadratic, interior)?",
           "instrument": "eigen-axis classification PASS/BOUNDED/FLAT"},
}

STATUSES = ("SOLVED", "SIDESTEPPED", "ASSUMED", "UNMENTIONED", "FAILED")
STATUS_MEANING = {
    "SOLVED": "established here, with a number and a script that would fail if it regressed",
    "SIDESTEPPED": "answered for a restricted case, restriction stated",
    "ASSUMED": "imported as a premise; the verdict inherits the assumption",
    "UNMENTIONED": "neither addressed nor acknowledged -- a finding, not a gap",
    "FAILED": "addressed and does not hold",
}

# --------------------------------------------------------------------------
# Section 4/5 -- closed verdict set. Anything not in here is prose, and prose is
# not a verdict. Note every entry is either a refusal or a statement of
# (in)distinguishability: none of them claims a model is correct.
# --------------------------------------------------------------------------
VERDICTS = {
    "indistinguishable_from_lcdm_within_current_data",
    "distinguishable_from_lcdm_at_stated_sigma",
    "untested_prior_dominated",
    "no_verdict_combinations_disagree",
    "no_verdict_criterion_unmentioned",
    "prediction_refused_no_perturbation_sector",
    "candidate_excluded_at_stated_sigma",
}

# --------------------------------------------------------------------------
# Section 5 -- things that are refused, with the reason attached. A report quotes
# the reason; it does not get to assert the conclusion anyway.
# --------------------------------------------------------------------------
REFUSALS = {
    "bayes_factor":
        "no evidence computation: minimisation and MCMC are not nested sampling, and a "
        "Bayes factor needs a stated prior AND convergence diagnostics (Stage 4)",
    "posterior_credible_interval":
        "only reported where a sampled posterior exists with diagnostics; a Hessian "
        "ellipse is not a credible interval",
    "growth_prediction":
        "the linear f*sigma8 amplitude is computed (C6a), but the perturbation sector "
        "beyond it -- C_l spectra, lensing, scale-dependent growth -- is undefined, so "
        "any growth/CMB prediction at that level is refused (C6b UNMENTIONED)",
    "single_combination_verdict":
        "DESI's evolving-dark-energy significance moves 2.8 -> 4.2 sigma on the SNe "
        "sample alone, so no verdict may rest on one combination (C5)",
    "viability_score":
        "no single scalar; the deliverable is a set of measured statements",
    "gaussian_error_on_a_flat_or_prior_bounded_parameter":
        "a non-quadratic or prior-truncated axis gets a one-sided limit, never a sigma",
    "confirmed_model":
        "an indistinguishable model is UNTESTED, not confirmed",
}

REQUIRED_ASSESSMENT_FIELDS = ("model", "spec_revision", "data_release", "date")


def make_ledger(assessment, criteria, refusals, verdict, nested_in_lcdm=None,
                claims=None, extra=None):
    """Assemble a ledger in the CRITERIA.md section-4 shape.

    criteria: iterable of dicts with at least {"id","status"}; evidence/measured optional.
    claims:   optional dict of numeric claims actually made, e.g. {"chi2_min": 7.15}.
              Present so the "refused AND reported as a number" rule is testable.
    """
    led = {
        "assessment": dict(assessment),
        "criteria": [dict(c) for c in criteria],
        "refusals": sorted(set(refusals)),
        "verdict": verdict,
    }
    if nested_in_lcdm is not None:
        led["nested_in_lcdm"] = bool(nested_in_lcdm)
    if claims:
        led["claims"] = dict(claims)
    if extra:
        led.update(extra)
    return led


def validate_ledger(ledger):
    """Return a list of human-readable violations of CRITERIA.md sections 4-5."""
    v = []
    if not isinstance(ledger, dict):
        return ["ledger is not a dict (%r)" % type(ledger).__name__]

    # -- section 3: no number without its version
    a = ledger.get("assessment") or {}
    if not isinstance(a, dict):
        v.append("assessment is not a dict")
        a = {}
    for f in REQUIRED_ASSESSMENT_FIELDS:
        if not str(a.get(f) or "").strip():
            v.append("assessment.%s missing or empty (section 3: no number without its "
                     "version)" % f)

    # -- section 2: every criterion exactly once, with a legal status
    rows = ledger.get("criteria") or []
    if not isinstance(rows, list) or not rows:
        v.append("criteria list missing or empty (section 2: an empty cell is a bug)")
        rows = []
    seen = {}
    for row in rows:
        if not isinstance(row, dict) or "id" not in row:
            v.append("criterion row without an id: %r" % (row,))
            continue
        cid = row["id"]
        if cid not in CRITERIA:
            v.append("unknown criterion id %r (not in the closed set)" % (cid,))
        if cid in seen:
            v.append("criterion %s appears more than once (section 4)" % cid)
        seen[cid] = row
        st = row.get("status")
        if st not in STATUSES:
            v.append("criterion %s has status %r, not one of %s"
                     % (cid, st, "/".join(STATUSES)))
    for cid in CRITERIA:
        if cid not in seen:
            v.append("criterion %s missing entirely (section 4: every id present once)"
                     % cid)

    # -- refusals must be a subset of the closed set
    refusals = ledger.get("refusals")
    if not isinstance(refusals, list):
        v.append("refusals missing or not a list")
        refusals = []
    for r in refusals:
        if r not in REFUSALS:
            v.append("refusal %r is not in the closed set (unknown refusals cannot be "
                     "quoted with a reason)" % (r,))

    # -- section 4: refusals non-empty when anything is UNMENTIONED or ASSUMED
    weak = [cid for cid, row in seen.items()
            if row.get("status") in ("UNMENTIONED", "ASSUMED")]
    if weak and not refusals:
        v.append("criteria %s are UNMENTIONED/ASSUMED but refusals is empty "
                 "(section 4)" % ", ".join(sorted(weak)))

    # -- section 5: no verdict at all when a criterion is UNMENTIONED
    unmentioned = [cid for cid, row in seen.items()
                   if row.get("status") == "UNMENTIONED"]
    verdict = ledger.get("verdict")
    if unmentioned:
        allowed = {"no_verdict_criterion_unmentioned", "prediction_refused_no_perturbation_sector",
                   "no_verdict_combinations_disagree", "untested_prior_dominated"}
        if verdict not in allowed:
            v.append("verdict %r issued while %s is UNMENTIONED (section 5: the report "
                     "names the gap or refuses)" % (verdict, ", ".join(sorted(unmentioned))))

    # -- section 5: verdict from the closed set
    if verdict not in VERDICTS:
        v.append("verdict %r is not in the closed set -- free text is not a verdict"
                 % (verdict,))

    # -- section 4: bayes_factor may not be both refused and reported as a number
    claims = ledger.get("claims") or {}
    if not isinstance(claims, dict):
        v.append("claims is not a dict")
        claims = {}
    for key in claims:
        if key == "bayes_factor" and "bayes_factor" in refusals:
            v.append("bayes_factor is listed in refusals AND reported as a number "
                     "(section 4/5)")
    if "bayes_factor" in refusals and any(
            k in claims for k in ("bayes_factor", "delta_ln_Z", "lnZ")):
        v.append("an evidence-like number is present while bayes_factor is refused")
    return v


# --------------------------------------------------------------------------
# Human-readable report scanner. Deliberately narrow: it looks for *assertions*
# of forbidden claims, and it ignores the report's own refusal lines (which
# mention the same words on purpose).
# --------------------------------------------------------------------------
_NEGATORS = re.compile(r"\b(no|not|never|without|refus\w*|unta\w*|undefined|"
                       r"prohibit\w*|must\s+not)\b", re.I)

_CLAIM_PATTERNS = [
    ("viability_score", re.compile(r"viability\s+score", re.I)),
    ("bayes_factor_claim", re.compile(
        r"(bayes\s+factor|\bln\s*Z\b|delta\s*ln\s*Z)[^\n]{0,60}?[-+]?\d", re.I)),
    ("confirmation_claim", re.compile(
        r"\b(confirms?|confirmed|proves?|proven|demonstrates?)\b[^\n.]{0,80}?"
        r"\b(model|hypothes[ie]s|lambda[\s-]*cdm|\u039bcdm)\b", re.I)),
    ("detection_claim", re.compile(r"\b\d+(\.\d+)?\s*(sigma|\u03c3)\s+detection\b", re.I)),
    ("single_dataset_verdict", re.compile(
        r"\b(only|just|solely)\s+(on|from)\s+(the\s+)?\w+\s+(data|dataset)\b[^\n.]{0,40}"
        r"\b(therefore|thus|so)\b", re.I)),
]


def scan_report_text(text):
    """Return [(rule, line_number, line)] for forbidden assertions in a report.

    A hit is forgiven when the *same clause* negates it ("no viability score is
    defined", "an indistinguishable model is UNTESTED, not confirmed"): a report must
    be free to say what it refuses to say. The negation window is only the 12
    characters immediately before the match -- tight on purpose, so that
    "there is no doubt that this confirms the model" still fires (the negator is not
    adjacent to the claim).
    """
    out = []
    for i, line in enumerate(str(text).splitlines(), 1):
        for name, pat in _CLAIM_PATTERNS:
            for m in pat.finditer(line):
                window = line[max(0, m.start() - 12):m.start()]
                if _NEGATORS.search(window):
                    continue
                out.append((name, i, line.strip()[:160]))
                break
    return out


def build_ledger(fits, combos, posterior=None, notes=None, growth=None):
    """Assemble the project's ledger from measured results.

    fits    : dict of fit records (chi2_min, params{...sigma}, unreliable, ...)
    combos  : sorted list of the dataset-combination keys actually fitted
    posterior: optional posterior record (from analyze_mcmc) -- if absent, credible
              intervals are refused rather than approximated
    growth  : optional growth-sector record (reports/growth.json) -- supplies the C6a
              evidence (f*sigma8 fit + its published anchors). Without it C6a is
              UNMENTIONED like C6b.
    """
    def any_flat():
        return any(r.get("unreliable") for r in fits.values() if "error" not in r)

    def all_interior():
        return not any(r.get("at_bound") for r in fits.values() if "error" not in r)

    refusals = ["bayes_factor", "growth_prediction", "single_combination_verdict",
                "viability_score", "confirmed_model"]
    if posterior is None:
        refusals.append("posterior_credible_interval")
    if any_flat():
        refusals.append("gaussian_error_on_a_flat_or_prior_bounded_parameter")

    criteria = [
        {"id": "C1", "status": "SOLVED", "evidence": "verify_theory.py, verify_cmb.py"},
        {"id": "C2", "status": "SOLVED", "evidence": "check_likelihood_plumbing.py"},
        {"id": "C3", "status": "SOLVED", "evidence": "verify_fitkit.py L1/L1b"},
        {"id": "C4", "status": "SOLVED",
         "evidence": "w0/wa pulls vs DESI DR2 Eq.24 reported as sigma",},
        {"id": "C5", "status": "SOLVED" if len(combos) >= 2 else "SIDESTEPPED",
         "evidence": "%d dataset combinations reported, none selected as best"
                      % len(combos),
         "measured": float(len(combos))},
        _c6a_row(growth),
        {"id": "C6b", "status": "UNMENTIONED", "evidence": None,
         "note": "C_l spectra, CMB lensing and scale-dependent growth: the model "
                 "specifies a background (plus, since 2026-12-14, the linear growth "
                 "amplitude) and nothing else, so predictions at that level are "
                 "REFUSED rather than estimated"},
        {"id": "C7", "status": "SOLVED",
         "evidence": "flat priors declared in BOUNDS; prior-vs-posterior widths in "
                     "mcmc_posterior.md"},
        {"id": "C8", "status": "SOLVED",
         "evidence": "w0waCDM contains Lambda-CDM at (w=-1, wa=0): a good fit is not "
                     "evidence for the extension"},
        {"id": "C9", "status": "SOLVED" if all_interior() else "SIDESTEPPED",
         "evidence": "eigen-axis classification PASS/BOUNDED/FLAT; sigma suppressed on "
                     "non-quadratic axes"},
    ]
    if notes:
        for row in criteria:
            if row["id"] in notes:
                row["note"] = notes[row["id"]]

    verdict = "no_verdict_criterion_unmentioned"
    return make_ledger(
        assessment={
            "model": "Lambda-CDM + w0waCDM controls fitted through the same harness; "
                     "no candidate model assessed yet",
            "spec_revision": "cosmoviability 0.1 + stage2 CMB leg (2026-12-12)",
            "data_release": "DESI DR2 (arXiv:2503.14738 v3); Pantheon+ (M marg.); "
                            "Planck-era compressed CMB priors (DESI Eq.A1/A2; CHW 2019)",
            "date": _today(),
        },
        criteria=criteria,
        refusals=refusals,
        verdict=verdict,
        nested_in_lcdm=True,
        claims=_claims(fits),
    )


def _c6a_row(growth):
    """C6a -- linear growth amplitude. SOLVED only when a measured growth record is given."""
    if not growth:
        return {"id": "C6a", "status": "UNMENTIONED", "evidence": None,
                "note": "no growth-sector fit supplied"}
    fits = growth.get("fits") or {}
    full = (fits.get("full") or {})
    late = (fits.get("late") or {})
    pub = growth.get("published") or {}
    ten = (pub.get("tension_sigma") or {})
    ds = growth.get("dataset") or {}
    ev = ("rsd.py + run_growth_fit.py: %s RSD points; Omega_m=%.4f, sigma8=%.4f "
          "vs published %s/%s; Planck15 tension %.2f -> %.2f sigma (full -> latest, "
          "ours; theirs %.2f -> %.2f); verify_growth.py 6 checks" % (
              ds.get("n", "?"), full.get("omega_m", float("nan")),
              full.get("sigma8", float("nan")), pub.get("omega_m", "?"),
              pub.get("sigma8", "?"),
              full.get("tension_sigma_ours", float("nan")),
              late.get("tension_sigma_ours", float("nan")),
              ten.get("full", float("nan")), ten.get("late", float("nan"))))
    desi = (growth.get("desi") or {}).get("fit")
    if desi:
        ev += ("; second dataset DESI DR1 full-shape %s bins: Omega_m=%.4f, sigma8=%.4f "
               "(DESI published 0.296/0.841)" % (desi.get("n", "?"),
                                                 desi.get("omega_m", float("nan")),
                                                 desi.get("sigma8", float("nan"))))
    row = {"id": "C6a", "status": "SOLVED", "evidence": ev,
           "note": "linear growth amplitude only: no lensing, no C_l spectra, no scale "
                   "dependence -- that is C6b, which stays UNMENTIONED"}
    if "omega_m" in full:
        row["measured"] = float(full["omega_m"])
    return row


def _today():
    import datetime
    return datetime.date.today().isoformat()


def _pull_sigma(fits):
    """Smallest |pull| in sigma among the published-anchor comparisons, if present."""
    best = None
    for r in fits.values():
        if "error" in r:
            continue
        for p in r.get("params", {}).values():
            if p.get("sigma"):
                pass
    return best


def _claims(fits):
    """Numeric claims a reader could quote, so the validator can check coherence."""
    out = {}
    vals = [r["chi2_min"] for r in fits.values() if "error" not in r]
    if vals:
        out["chi2_min"] = float(min(vals))
    return out
