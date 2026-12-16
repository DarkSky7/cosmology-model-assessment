# Stage 3 spec — pre-registered criteria and the obstacle ledger

**Status:** specification. Nothing here is implemented yet; Stage 3 implements it.
**Written:** 2026-12-11. **Method adopted from:** Loader, Oppenheim & Osborne,
*How to train your slop cannon* (CC-BY-4.0, `Open-Science-Ledger/how-to-train-your-slop-cannon`)
and Oppenheim, *Has AI come for quantum gravity?* (Nov 26, 2026).

**Why this document exists.** A criterion chosen after seeing Δχ² is not a criterion — it is a
description of the result you already have. Every rule below is fixed *before* a fit is run, so
that the fit is being judged by something it could not have influenced. The episode that makes
the case is recorded in §3: a 70-page claimed result, three critiques, and no two of them
auditing the same version of the paper.

**Scope note.** We adopt the *method* from the quantum-gravity episode, not its physics. A
model that specifies only an expansion history has no perturbation sector, no microstate count
and no Hilbert space; those questions are out of scope and the tool must say so rather than
borrow a verdict.

---

## 1. The criteria — fixed before any fit, never reordered

Each is measured by code that already exists, so "passing" is a number, not an opinion.

| ID | Question | Measured by | PASS means |
|---|---|---|---|
| **C1** | Is the model background faithful to a Boltzmann code? | `scripts/check_camb_agreement.py`, `verify_theory.py` | w(a)=−1 reproduces CAMB; grid convergence < 1e-5 |
| **C2** | Is the data plumbing actually wired? | `scripts/check_likelihood_plumbing.py` | published point counts in use; per-point distances vs Cobaya < 1e-9 |
| **C3** | Is the estimator unbiased and correctly normalised? | `verify_fitkit.py` (L1) | injection-recovery bias within stated bound; Δχ² calibration on true-ΛCDM mocks |
| **C4** | Do the data **distinguish** the extra parameter from its ΛCDM value? | `scripts/run_fit.py` | reported as a measurement in σ; "indistinguishable" is a *result*, not a failure |
| **C5** | Does the verdict survive swapping datasets? | `run_fit.py`, every combination given | every combination reported; no best-of-N |
| **C6a** | Is the linear growth amplitude (f·σ8) predicted and measured? | `cosmoviability/rsd.py`, `verify_growth.py`, `run_growth_fit.py` | the growth axis is computed on the model's own CAMB background and fitted to 63 RSD points; published anchors reproduced |
| **C6b** | Is the full perturbation sector (C_ℓ spectra, lensing, scale dependence) specified? | declared in the model spec | if only H(z) + linear growth is specified → **prediction refused**, not estimated |
| **C7** | Is the posterior prior-dominated? | prior width vs posterior width | ratio reported; if prior-dominated, interval labelled uninformative |
| **C8** | Is ΛCDM a member of the candidate family? | model spec | if yes, stated up front: "a good fit is not evidence for the candidate" |
| **C9** | Is every quoted σ a real measurement (quadratic surface, interior minimum)? | eigen-axis classification in `run_fit.fit` (`PASS`/`BOUNDED`/`FLAT`) | σ quoted only on `PASS` axes; a `BOUNDED` axis gets a one-sided limit and a `FLAT`/non-quadratic axis gets no σ at all |

**C9 was missing from this table until 2026-12-12** although the Stage 1b report was already
emitting it — spec and implementation had drifted, which is exactly the failure mode this
document is meant to prevent. Stage 3 added it here; the ledger validator
(`cosmoviability/refusals.py`) now rejects any criterion id that is not in the closed set,
so the next drift fails loudly instead of silently.

**C8 is the one that bites.** A family containing ΛCDM as a special case is a *nested* model: it
can fit beautifully while being structurally untestable. This must be printed in the report
header, not buried.

## 2. Classification vocabulary (adopted, with attribution)

Every criterion above is assigned exactly one status. The taxonomy is Oppenheim's audit of a
claimed quantum-gravity result, which classified 21 known obstacles as **1 solved, 7 sidestepped,
6 assumed past, 7 unmentioned** — and the *distribution* was the finding, not any single row.

- **SOLVED** — established here, with a number and a script that would fail if it regressed.
- **SIDESTEPPED** — the criterion is answered for a restricted case, and the restriction is
  stated. Answers *this* model, not the family.
- **ASSUMED** — imported as a premise. Legal only if named, and only if the report says the
  verdict inherits the assumption.
- **UNMENTIONED** — neither addressed nor acknowledged. **An UNMENTIONED row is a finding.** It
  is the failure mode that survives peer review, because it is invisible rather than wrong.
- **FAILED** — addressed and does not hold. This is the most honest row and the easiest to write.

Rule: the ledger must classify **all** criteria. An empty cell is a bug, not a gap.

## 3. Version discipline — the transferable lesson

The references Mike supplied are correct, and every one of them audits a paper that has since
moved:

- Chandrasekaran, arXiv:2611.34924 — **v1 Nov 25, v2 Nov 30, v3 Dec 3, v4 Dec 9** (70 pages).
- Oppenheim's critique — **Nov 26**, i.e. against **v1**.
- Mogni's comment, arXiv:2611.40520 — submitted **Nov 30, 06:01 UTC**, which is **7.5 hours
  *before* v2** existed (v2 posted 13:36 UTC the same day).
- Mogni's central objection (the gluing argument's finite-norm result *is* the assumption of
  finite dimensionality, so it is circular) is **not cited anywhere in v4** — checked: zero
  occurrences of "Mogni" in the v4 HTML. Meanwhile Oppenheim's third test (does it reduce to GR
  classically?) *is* now addressed in v3/v4.

So the filed record contains three critiques of a paper, and **not one of them is against the
current version**. Nothing about that is dishonest; it is just what happens when a fast-moving
claim meets slow commentary.

**Rules this gives us:**

1. Every assessment names **the version and date audited**, and whether a later version exists.
2. Every critique in the ledger names **the version it targeted** — so a rebuttal in v4 is not
   read as a rebuttal of a comment written against v2.
3. Our own analogues get the same treatment: **data release** (DESI DR1 vs DR2), **likelihood
   package version**, **model spec revision**. A χ² is meaningless without a named release.
4. Never compare numbers from two different releases in one Δχ².

## 4. Machine-readable ledger — `reports/criteria.json`

L5 needs a fixture that **must be refused**, and that is only testable if the ledger is data:

```json
{
  "assessment": {"model": "...", "spec_revision": "...", "data_release": "...", "date": "..."},
  "criteria": [
    {"id": "C1", "status": "SOLVED", "evidence": "verify_theory.py", "measured": 5.8e-16},
    {"id": "C6a", "status": "SOLVED", "evidence": "run_growth_fit.py"},
    {"id": "C6b", "status": "UNMENTIONED", "evidence": null}
  ],
  "nested_in_lcdm": true,
  "refusals": ["bayes_factor", "growth_prediction", "single_combination_verdict"],
  "verdict": "indistinguishable_from_lcdm_within_current_data"
}
```

Validation rules the reporter must enforce:

- every criterion ID present exactly once;
- `refusals` non-empty when any criterion is `UNMENTIONED` or `ASSUMED`;
- `bayes_factor` cannot appear in `refusals` **and** be reported as a number;
- verdict ∈ a closed set — free text is not a verdict.

## 5. What the report must never emit

Extending the rules already in `ROADMAP.md`:

- No single "viability score".
- No Bayes factor without a stated prior **and** convergence diagnostics. (Under Stage 1b we do
  *minimisation*, not nested sampling — so **no Bayes factor at all** until Stage 4.)
- No growth/CMB prediction when the perturbation sector is unspecified (C6b). The linear f·σ8 amplitude (C6a) is measured and may be quoted; anything beyond it may not.
- No verdict from one dataset combination (C5) — DESI's evolving-DE significance moves
  **2.8σ → 4.2σ** on the SNe sample alone.
- **No verdict when any criterion is UNMENTIONED** — the report names the gap or refuses.
- **No "confirms"** for an indistinguishable model. It is *untested*, and saying so is the
  deliverable.
- **No number without its version** (§3).

## 6. Attribution

The criteria-plus-classification method is Loader, Oppenheim & Osborne, CC-BY-4.0. We adopt the
method with attribution and vendor none of their text. Our three tests are specific to
background-level cosmology (C1–C3 have no counterpart in their quantum-gravity setting), and
their microstate-counting and diffeomorphism tests have no counterpart here — that asymmetry is
the honest reason we borrow the *shape* of the audit and not its contents.

## 7. Implemented (Stage 3, 2026-12-12)

The spec above is prose; prose cannot enforce prose. It is now executable:

- **`cosmoviability/refusals.py`** — the closed sets (`CRITERIA` C1–C9, `STATUSES`,
  `VERDICTS`, `REFUSALS` with a reason attached to each), plus
  `validate_ledger()` and `scan_report_text()`. Every rule returns a *violation message*,
  not a boolean, so a failure names the offending row or sentence.
- **`scripts/build_criteria.py`** — assembles `reports/criteria.json` from the measurement
  reports, computes C5/C7/C9 from data rather than asserting them, validates the ledger,
  and scans every shipped report. Exit code is non-zero on any violation, so it can gate
  a release.
- **`tests/test_refusals.py`** — 22 negative tests. Every rule is exercised with input that
  MUST fail, including six mutations of our own real ledger (`drop criterion`, `wrong
  status`, `positive verdict during UNMENTIONED`, `refusals wiped`, `evidence number
  smuggled in`, `version dropped`). A validator that has only ever seen valid data is
  decoration.

Two enforcement details worth knowing, because both were bugs first:

1. **A report must be free to say what it refuses to say.** The text scanner forgives a hit
   only when the negation is *adjacent* (12 characters), so "- no viability score is
   defined" passes while "there is no doubt that this confirms the model" still fails.
2. **A sampled posterior is quoted only with diagnostics.** `posterior_credible_interval`
   stays in `refusals` until the chains report R−1 < 0.05 on w0 and wa and ESS > 500;
   before that the ledger refuses the interval instead of approximating it with a Hessian.

Current ledger (2026-12-15, after the C6 split): C1–C5, C6a, C7–C9 SOLVED; **C6b
UNMENTIONED by design** (no C_ℓ spectra, lensing or scale dependence), which still forces
the verdict to `no_verdict_criterion_unmentioned` — the spec's §5 rule doing its job on our
own output. C6a was split out on 2026-12-14 when the linear growth amplitude was measured
(`reports/growth.md`): a SOLVED row with a number behind it, added to the ledger without
changing the verdict.
