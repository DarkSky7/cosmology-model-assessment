# Roadmap — cosmology model viability assessor

Principle: **build the cheapest thing that can answer the question, then widen only when
the data can support the extra machinery.** Every stage states its effort and its
projected DeepSeek spend, and the spend line is re-measured (not re-guessed) as stages
close.

Measurement basis for money: `scripts/spend.py` computes cost from the per-session token
counts Hermes already records in `state.db`, at DeepSeek's published off-peak flash
rates (cache hit $0.003 / cache miss $0.15 / output $0.60 per 1M; peak = 2x). Measured
2026-12-08: a heavy one-topic build session with ~30 tool calls costs **≈$0.20 off-peak**
(233k input, 154k output, 21M cache-read). That is the unit used below.

---

## Stage 0 — cost/complexity estimate  ✅ done 2026-12-08

`COST-COMPLEXITY-ESTIMATE.md`. Verdict: do not build the general tool; build a null-test
harness. **Spent: $0.009** (measured).

## Stage 1a — model layer  ✅ done 2026-12-08

`cosmoviability/models.py` + `tests/test_models.py` (14 tests, all passing). Three
models behind one interface: `LCDM` (the null hypothesis), `HolographicDE` (Li 2004
event-horizon HDE), `TabulatedH` (bring-your-own H(z), refuses to extrapolate).

Two things this stage bought, both worth more than the code:

1. **The forward-integration trap is real and silent.** Integrating the HDE ODE forward
   from Ω_DE(a_min)=1e-8 lands at Ω_DE ≈ 1e-5 today *for every c* — a matter-only
   universe that still returns a plausible-looking table and a wrong w(z). The correct
   setup fixes Ω_DE today from flatness and integrates **backward**, with c shaping w(z)
   only. Pinned by `test_hde_initial_condition_is_todays_not_early_universe`.
2. **"c = 1 is exactly ΛCDM" is false as usually stated.** w = −1/3 − 2√Ω_DE/(3c), so
   c = 1 needs Ω_DE → 1 to give w = −1; at Ω_DE = 0.685 it predicts w = −0.885 today.
   And c → ∞ gives w → −1/3, not −1. `LCDM_limit_note()` says this precisely.

**Spent: ≈$0.20** (measured, this session).

## Stage 1b — data ingest + null test  ▶ next

Ingest, with full citations in the code:
- SNe Ia: a **binned** Hubble diagram (stat + systematics covariance) — binned first,
  because the unbinned Pantheon+ release is ~2 GB and buys nothing for a screening test.
- BAO: DESI DR2 measurements of D_M/r_d, D_H/r_d, D_V/r_d.
- CMB: **compressed** shift parameters (R, ℓ_A, ω_b, ω_c) rather than the full Planck
  TT,TE,EE likelihood — 10x cheaper and adequate for a verdict.
- H(z): cosmic-chronometer compilation.
- fσ8: only if the model's perturbation sector is specified (usually it is not — Stage 3).

Then: χ² over (Ω_m, c) or (Ω_m, w), and the report gives **Δχ², ΔAIC, ΔBIC, and the
decisive number: is c distinguishable from its Λ-like value at all?**

Effort: **1.5–2.5 days**. Turns: 3–5. **Projected: $0.6–1.2 off-peak.**

Risk: dataset licensing/citation hygiene, and the temptation to cherry-pick a sample
combination — the DESI evolving-DE significance itself swings 2.8σ→4.2σ purely by
swapping the SNe sample, so the harness must report every combination it was given.

## Stage 2 — validation against published results

The harness is worthless until it reproduces someone else's numbers: ΛCDM fit to the
SNe-only Hubble diagram, and a w0waCDM contour that matches a published analysis within
its stated errors. No new features until this passes.

Effort: **1–2 days**. Turns: 2–4. **Projected: $0.4–0.9.**

## Stage 3 — refusal logic and the honest report

Encode what the tool must *not* say: no single "viability score", no Bayes factor
without a stated prior and convergence diagnostics, no CMB/growth prediction when the
perturbation sector is unspecified, no verdict from one dataset combination. This is the
stage that decides whether the output is a result or a horoscope.

Effort: **0.5–1 day**. Turns: 1–2. **Projected: $0.2–0.5.**

## Stage 4 (optional) — full inference: Cobaya/CLASS + nested sampling

Only once 1b–3 are green. Replaces the tabulated-H approximation with a real `Theory`
class, adds MCMC and dynesty evidence. Effort: **4–8 days**, and the cost shifts from
tokens to **machine time**: ~17–85 CPU-hours per converged 6–8 parameter chain, 2–6 h
wall per assessment (6–20 h with evidence). On this box that is overnight, not
interactive.

Turns: 4–8. **Projected: $0.8–2.0** tokens, plus local compute (electricity, not tokens).

---

## Running total (token spend, off-peak)

| stage | status | effort | projected $ | actual $ |
|---|---|---|---|---|
| 0 estimate | done | — | 0.01 | 0.009 |
| 1a model layer | done | 0.5 d | 0.15 | 0.20 |
| 1b ingest + null test | next | 1.5–2.5 d | 0.6–1.2 | — |
| 2 validation | — | 1–2 d | 0.4–0.9 | — |
| 3 refusal logic | — | 0.5–1 d | 0.2–0.5 | — |
| 4 full inference (opt) | — | 4–8 d | 0.8–2.0 | — |
| **narrow slice (0–3)** | | **3.5–6 d** | **$1.2–2.8** | **$0.21 so far** |

The honest headline: **the tokens are not the cost.** The whole narrow slice is a few
dollars of inference; the real budgets are your attention for validation and, at Stage 4,
overnight CPU time. Any stage that starts to look expensive in tokens means the work has
turned into churn.

## What "viable" will mean, fixed now so it cannot drift later

A model is *not* called viable because χ²/dof ≈ 1 (any free amplitude achieves that). The
report will state: the posterior median and 68% interval for every parameter; whether the
data pull the model's extra parameter away from its ΛCDM value by more than the prior
width; ΔAIC and ΔBIC relative to ΛCDM; and, explicitly, that an indistinguishable model is
**not** thereby confirmed — it is untested.
