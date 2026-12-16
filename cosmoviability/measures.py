"""Typed fitness-measure registry.

Every number this project can produce about a candidate model is registered here
*before* it is stored, so that the space has a known set of dimensions rather than
whatever happened to be printed.

Two properties are enforced by this module and relied on by `space.py`:

1. **Direction is declared, and `neutral` is a real answer.**  ``w0`` is not
   "better" when it is further from -1 -- that is the entire subject of the
   study.  A dimension whose direction is unknown must say ``neutral`` rather
   than inherit an accidental default, because a mislabelled direction silently
   turns a projection into a leaderboard.

2. **Non-measurement is a value.**  A dimension that exists but was not measured
   is recorded as ``refused`` / ``not_computed`` / ``unavailable`` / ``not_applicable``
   with a reason, never by omitting the row.  ``refusals.py`` treats an
   unmentioned criterion as a finding; the same rule applies to a missing
   measurement.  ``space.py`` therefore always knows whether a hole is a hole or
   a decision.

Declared axes ("composites") are additionally required to be
**population-independent**: their value depends only on the candidate's own
measurements.  A coordinate that shifts when an unrelated paper is added to the
queue is not a coordinate.  Data-driven axes (PCA) are flagged as
population-relative instead, and must be recomputed and re-reported whenever the
population changes.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

# --------------------------------------------------------------------------
# Controlled vocabularies.  Anything outside these tuples is a bug, not a
# new case -- `validate_registry()` fails the build for it.
# --------------------------------------------------------------------------
FAMILIES = (
    "fit",         # raw goodness of fit
    "evidence",    # difference of information criteria against the reference model
    "tension",     # distance from the LCDM value, in sigma where a sigma exists
    "outcome",     # what the model PREDICTS (used as axes, never as merit)
    "diagnostic",  # quality-of-inference instruments (C7, C9, convergence)
    "cost",        # compute spent, so a cheap refusal can be told from an expensive one
    "metadata",    # structural facts about the specification
)

DIRECTIONS = (
    "lower_better",    # smaller is evidence in favour (AIC, tension-to-a-null ... no: see reading)
    "higher_better",   # larger is evidence in favour
    "lower_abs_better",# closer to zero is better
    "neutral",         # no merit ordering; a coordinate, not a score
)

# Statuses for a dimension that exists but carries no usable number.
MEASUREMENT_STATUSES = ("measured", "refused", "not_computed", "unavailable", "not_applicable")


@dataclass(frozen=True)
class Measure:
    id: str
    label: str
    family: str
    unit: str
    direction: str
    reading: str
    combo_scoped: bool = False   # True when the value is per dataset combination

    def to_dict(self):
        return asdict(self)


def _m(id, label, family, unit, direction, reading, combo_scoped=False):
    assert family in FAMILIES, f"{id}: bad family {family}"
    assert direction in DIRECTIONS, f"{id}: bad direction {direction}"
    return Measure(id, label, family, unit, direction, reading, combo_scoped)


# --------------------------------------------------------------------------
# The registry.  IDs are stable: they are keys in the SQLite store and in every
# committed JSON export, so renaming one is a migration, not an edit.
# --------------------------------------------------------------------------
MEASURES = {m.id: m for m in [

    # -- raw fit -----------------------------------------------------------
    _m("chi2", "chi-square at the minimum", "fit", "dimensionless", "lower_better",
       "Goodness of fit in the model's own units. NOT comparable across "
       "parameterisations with different free parameters -- use delta_aic for that.",
       combo_scoped=True),
    _m("dof", "degrees of freedom", "fit", "count", "neutral",
       "n_data - n_free_params for this combination.", combo_scoped=True),
    _m("n_data", "number of data points", "fit", "count", "neutral",
       "Size of the combination's likelihood.", combo_scoped=True),
    _m("chi2_per_dof", "reduced chi-square", "fit", "dimensionless", "lower_better",
       "chi2/dof. Diagnostic only; the likelihood is not Gaussian in the SNe "
       "systematics, so a value near 1 is not a validation.",
       combo_scoped=True),

    # -- evidence against the reference model ------------------------------
    _m("delta_chi2_vs_lcdm", "Delta chi-square (model - LCDM)", "evidence",
       "dimensionless", "lower_better",
       "MODEL minus LCDM, the same convention as the AIC/BIC rows below and as "
       "synthetic.py (checked against the stored w0wa rows on 2026-12-16: pp_bao "
       "delta_chi2 = -4.8997 because w0waCDM has the LOWER chi2). NEGATIVE means "
       "the candidate fits better. The direction was 'higher_better' until "
       "2026-12-16, which contradicted every stored value (the id is a stable key, "
       "the direction was not). Still not an evidence statement: 1 free parameter "
       "cannot be compared with 2 without the penalty term.", combo_scoped=True),
    _m("n_extra_params", "extra parameters over LCDM", "evidence", "count",
       "lower_better", "Parsimony cost, the currency of AIC/BIC.", combo_scoped=True),
    _m("delta_aic_vs_lcdm", "Delta AIC (model - LCDM)", "evidence", "dimensionless",
       "lower_better",
       "AIC_model - AIC_LCDM. Negative favours the candidate. Assumes the two "
       "models are nested or at least share a likelihood normalisation.",
       combo_scoped=True),
    _m("delta_bic_vs_lcdm", "Delta BIC (model - LCDM)", "evidence", "dimensionless",
       "lower_better",
       "BIC_model - BIC_LCDM. Penalises parameters harder than AIC; quoted for "
       "the same combinations so the two can disagree out loud.",
       combo_scoped=True),
    _m("delta_dic_vs_lcdm", "Delta DIC (model - LCDM)", "evidence", "dimensionless",
       "lower_better",
       "Deviance information criterion. Only defined where a posterior exists; "
       "absent otherwise rather than approximated from a Hessian.",
       combo_scoped=True),

    # -- tension with LCDM -------------------------------------------------
    _m("w0", "w0 (dark-energy EoS today)", "outcome", "dimensionless", "neutral",
       "An output, not a merit. This project exists because the distance from "
       "-1 is contested, so no direction can be assigned.",
       combo_scoped=True),
    _m("wa", "wa (EoS evolution)", "outcome", "dimensionless", "neutral",
       "As w0: a coordinate the model predicts.", combo_scoped=True),
    _m("sigma_w0", "sigma(w0)", "outcome", "dimensionless", "lower_better",
       "Lower means better constrained. Only present when the axis is quadratic "
       "and interior (C9); a one-sided limit is stored as a refusal instead.",
       combo_scoped=True),
    _m("sigma_wa", "sigma(wa)", "outcome", "dimensionless", "lower_better",
       "As sigma_w0, including the C9 restriction.", combo_scoped=True),
    _m("w0_pull_vs_lcdm", "|w0+1| / sigma(w0)", "tension", "sigma", "neutral",
       "Distance of w0 from -1 in its own sigma. Rising = greater departure from "
       "LCDM. That is a fact about the data, not a merit ordering, and it moves "
       "by more than a factor of two between SNe samples (C5).",
       combo_scoped=True),
    _m("wa_pull_vs_lcdm", "|wa| / sigma(wa)", "tension", "sigma", "neutral",
       "As w0_pull_vs_lcdm.", combo_scoped=True),

    # -- other predicted outcomes -----------------------------------------
    _m("H0", "H0", "outcome", "km/s/Mpc", "neutral",
       "Predicted expansion rate today.", combo_scoped=True),
    _m("sigma_H0", "sigma(H0)", "outcome", "km/s/Mpc", "lower_better",
       "Absent where the H0 principal axis is BOUNDED/FLAT rather than quadratic.",
       combo_scoped=True),
    _m("omega_m", "Omega_m", "outcome", "dimensionless", "neutral",
       "Predicted matter density today.", combo_scoped=True),
    _m("sigma_omega_m", "sigma(Omega_m)", "outcome", "dimensionless", "lower_better",
       "As sigma_H0.", combo_scoped=True),
    _m("holographic_c", "c (HolographicDE knob)", "outcome", "dimensionless",
       "neutral",
       "The one free knob of the event-horizon holographic DE model: "
       "rho_DE = 3 c^2 M_p^2 / R_h^2 on the future event horizon. NOT a "
       "Lambda-CDM parameter and not comparable to one (c -> infinity gives "
       "w -> -1/3, and c = 1 reaches w = -1 only as Omega_DE -> 1, so the "
       "family does not contain LCDM). Stored so a view can show which knob "
       "value produced a fit, never as a merit ordering.", combo_scoped=True),
    _m("sigma_holographic_c", "sigma(c), holographic knob", "outcome",
       "dimensionless", "lower_better",
       "Inverse-Hessian error on the knob where the axis is quadratic and "
       "interior (C9); a bounded or flat axis is stored as a refusal, not a "
       "number.", combo_scoped=True),

    # -- inference-quality diagnostics ------------------------------------
    _m("constraining_power", "prior width / posterior width", "diagnostic",
       "ratio", "higher_better",
       "C7. A ratio near 1 means the posterior is the prior in disguise, and the "
       "quoted constraint is not one.", combo_scoped=True),
    _m("sigma_ratio_vs_published", "our sigma / published sigma", "diagnostic",
       "ratio", "neutral",
       "Comparability diagnostic against the published analysis. 1.0 means the "
       "same amount of information was extracted. It is NOT a quality score: a "
       "value below 1 was measured here to be the signature of a Hessian ellipse "
       "standing in for a banana, not of a better fit.",
       combo_scoped=True),
    _m("hessian_over_posterior_sigma", "Hessian sigma / posterior sigma",
       "diagnostic", "ratio", "neutral",
       "How much of the constraint was Gaussiansation. Measured at 0.39-0.48 for "
       "this pipeline before the MCMC leg.", combo_scoped=True),
    _m("r_minus_one", "Gelman-Rubin R-1", "diagnostic", "dimensionless",
       "lower_better", "Chain convergence. Above ~0.01 the posterior numbers are "
       "not usable and are stored as refused.", combo_scoped=True),
    _m("min_ess", "minimum effective sample size", "diagnostic", "count",
       "higher_better", "Below ~500 the tail quantiles are noise.", combo_scoped=True),

    # -- cost -------------------------------------------------------------
    _m("wall_seconds", "wall clock", "cost", "s", "lower_better",
       "How long the evaluation took. A refused candidate that cost 3 seconds and "
       "one that cost 3 hours are different findings.",
       combo_scoped=True),
    _m("cpu_seconds", "CPU time", "cost", "s", "lower_better",
       "Parallelism-corrected cost.", combo_scoped=True),

    # -- structural metadata ----------------------------------------------
    _m("n_free_params", "free parameters", "metadata", "count", "neutral",
       "Model complexity, before any data are fitted."),
    _m("declares_perturbations", "declares a perturbation sector", "metadata",
       "bool", "higher_better",
       "C6b. 0 means no perturbation sector beyond the linear growth amplitude, so "
       "C_l/lensing dimensions are 'not_applicable' rather than missing."),
    _m("is_nested_in_lcdm", "contains LCDM as a member", "metadata", "bool",
       "higher_better",
       "C8. If false, a Delta-chi-square against LCDM is comparing non-nested "
       "models and the likelihood-ratio reading does not apply."),
]}


# --------------------------------------------------------------------------
# Declared composite axes.
#
# These are the interpretable coordinates: each is a named function of a
# candidate's own measurements, with the formula written down in the registry so
# a reader can recompute it by hand.  They are the *primary* basis for
# projection; PCA is the secondary, population-relative cross-check.
#
# Every formula is population-independent.  `requires` is an "any of" list: if
# none of the underlying measurements exists, the axis is absent (not zero, and
# not imputed).
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class CompositeAxis:
    id: str
    label: str
    requires: tuple
    formula: str
    reading: str
    direction: str = "neutral"

    def to_dict(self):
        return asdict(self)


COMPOSITES = {a.id: a for a in [
    CompositeAxis(
        "evidence_vs_lcdm",
        "evidence vs LCDM (worst combination)",
        ("delta_aic_vs_lcdm", "delta_bic_vs_lcdm"),
        "-(max over combinations of delta_aic_vs_lcdm)",
        "Higher = the candidate is favoured over LCDM by AIC on its weakest "
        "combination. Using the worst combination rather than the best is C5 "
        "applied to a coordinate: a preference that exists on one sample only is "
        "not allowed to become a coordinate.",
        "higher_better"),
    CompositeAxis(
        "parsimony_penalty",
        "parsimony penalty",
        ("n_extra_params", "n_free_params"),
        "-(n_free_params)",
        "Higher = fewer parameters. Plain complexity, kept as its own axis so it "
        "can be seen rather than folded into a score.",
        "higher_better"),
    CompositeAxis(
        "departure_from_lcdm",
        "departure from LCDM (max sigma pull)",
        ("w0_pull_vs_lcdm",),
        "max over combinations of w0_pull_vs_lcdm",
        "Higher = stronger measured departure from w=-1. NOT merit: this axis is "
        "the subject of the study, not its verdict.",
        "neutral"),
    CompositeAxis(
        "w0_spread_across_combos",
        "instability of w0 across combinations",
        ("w0",),
        "max(w0) - min(w0) over combinations",
        "Higher = the candidate's own answer moves when the dataset changes. The "
        "C5 diagnostic as a coordinate.",
        "neutral"),
    CompositeAxis(
        "agreement_with_published_precision",
        "agrees with published precision",
        ("sigma_ratio_vs_published",),
        "1 - mean over combinations of abs(log(sigma_ratio_vs_published))",
        "1.0 = extracts the same information as the published analysis. Below 1 "
        "means this pipeline's errors are too tight, which is a property of the "
        "inference, not of the model.",
        "higher_better"),
    CompositeAxis(
        "constraining_power",
        "constraining power (prior/posterior width)",
        ("constraining_power",),
        "min over combinations of constraining_power",
        "Higher = the data, not the prior, are setting the constraint (C7).",
        "higher_better"),
]}


def get(measure_id: str) -> Measure:
    if measure_id not in MEASURES:
        raise KeyError(f"unregistered measure {measure_id!r}; register it in "
                       f"cosmoviability/measures.py before storing it")
    return MEASURES[measure_id]


def by_family(family: str):
    assert family in FAMILIES, f"bad family {family}"
    return [m for m in MEASURES.values() if m.family == family]


def validate_registry() -> list:
    """Return a list of self-consistency violations (empty list == clean).

    Exists because a registry is the kind of thing that drifts quietly: a
    composite referring to a renamed measure would otherwise just never fire.
    """
    v = []
    for mid, m in MEASURES.items():
        if mid != m.id:
            v.append(f"key {mid!r} != measure id {m.id!r}")
        if not m.reading.strip():
            v.append(f"{mid}: empty reading")
        # Guard the failure that matters: an outcome VALUE must not be merit-ordered
        # (w0 further from -1 is not "better").  A sigma_* IS a precision and
        # legitimately has a direction -- smaller uncertainty is better.  The first
        # version of this check rejected the sigmas too.
        if m.direction == "lower_better" and m.family == "outcome"                 and not mid.startswith("sigma_"):
            v.append(f"{mid}: an outcome value must be 'neutral'; only a sigma_* "
                     f"(a precision) may carry a merit direction")
    for aid, a in COMPOSITES.items():
        if aid != a.id:
            v.append(f"composite key {aid!r} != id {a.id!r}")
        for r in a.requires:
            if r not in MEASURES:
                v.append(f"composite {aid}: requires unknown measure {r!r}")
        if a.direction not in DIRECTIONS:
            v.append(f"composite {aid}: bad direction {a.direction!r}")
    return v


def registry_document():
    """JSON-ready complete registry, for `reports/space/registry.json`."""
    return {
        "families": list(FAMILIES),
        "directions": list(DIRECTIONS),
        "measurement_statuses": list(MEASUREMENT_STATUSES),
        "measures": [MEASURES[k].to_dict() for k in sorted(MEASURES)],
        "composites": [COMPOSITES[k].to_dict() for k in sorted(COMPOSITES)],
    }


if __name__ == "__main__":
    import json
    problems = validate_registry()
    if problems:
        for p in problems:
            print("FAIL", p)
        raise SystemExit(1)
    print(f"registry OK: {len(MEASURES)} measures, {len(COMPOSITES)} composites")
    print(json.dumps(registry_document(), indent=1)[:400])
