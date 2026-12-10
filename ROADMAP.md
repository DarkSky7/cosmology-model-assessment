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

## Reuse ledger — fleet doctrine, applies to every stage  (added 2026-12-09)

Standing rule from Mike (2026-12-09), now in every agent's SOUL.md as the
`REUSE-FIRST` block and in the shared `reuse-first` skill: **maximise use of
existing public-domain / open-source resources; build only the part nothing
provides.** Each stage below must carry its own survey before it starts, and the
survey's effect on the estimate.

Verified with `reuse-scan.py` (shared skill) on 2026-12-09:

| package | version | released | licence (raw) | gate |
|---|---|---|---|---|
| cobaya | 3.6.2 | 2026-03-27 | `LGPL-3.0-or-later AND LicenseRef-GFDL-1.3-or-later` | COPYLEFT-LIB — import only |
| getdist | 1.7.7 | 2026-05-08 | `LGPL-3.0-or-later` | COPYLEFT-LIB — import only |
| camb | 2.0.5 | 2026-10-14 | `LicenseRef-LGPLv3-arxiv` | COPYLEFT-LIB — import only |
| astropy | 8.0.3 | 2026-11-17 | `BSD-3-Clause` | PERMISSIVE |

Two licence-metadata traps found by running the scan rather than trusting the
docs — both would have produced a wrong adoption verdict:

1. **Compound SPDX expressions (PEP 639).** Cobaya's licence is not the string
   "LGPL"; it is `LGPL-3.0-or-later AND LicenseRef-GFDL-1.3-or-later`. Read `AND`
   as "the stricter obligation governs", `OR` as "take the branch we can use".
2. **`LicenseRef-` names.** CAMB ships `LicenseRef-LGPLv3-arxiv`, outside the
   SPDX list. Classify by the family named inside it, and read the text before
   adopting — do not let it fall through to "unknown".

What stays ours (unchanged, and now confirmed as the only part with no upstream):
entropic model → tabulated `H(z)`; the comparison/verdict logic; the refusal
rules. Everything else is a dependency.

## Stage 1b — data ingest + null test  ▶ next  (revised down: reuse, don't reinvent)

Mike's instruction — maximise use of existing public resources — changes this stage a
lot, and for the better. Verified 2026-12-08 against the Cobaya docs:

| need | existing implementation | licence |
|---|---|---|
| SNe Ia | `sn.pantheonplusshoes`, `sn.desy5`, `sn.jla` (Cobaya likelihoods, incl. systematics) | LGPL |
| BAO | `bao.desi_dr2` (plus DESI DR1/DR2 variants) | LGPL |
| CMB | `planck_2018_*` likelihoods, or compressed shift parameters | LGPL |
| sampling / evidence | Cobaya samplers: MCMC, `dynesty`, `polychord` | LGPL |
| theory | CAMB (tabulated `w(a)` via `use_tabulated_w`) or CLASS (custom fluid modules) | LGPL |
| plots / tables | `getdist` | LGPL |

**Consequence: essentially no data ingest has to be written.** The prior plan (hand-rolled
Pantheon+ parsing, BAO covariance assembly, compressed-CMB ingest, ~1.5–2.5 days) mostly
disappears. What remains uniquely ours is the part no package provides: mapping an
entropic model to a tabulated `H(z)`, the comparison logic, and the refusal rules.

Revised Stage 1b: wire those likelihoods to our `Theory` hook, run a **ΛCDM and a
w0waCDM fit as the control**, and report Δχ² / ΔAIC / ΔBIC plus whether the model's extra
parameter is distinguishable from its ΛCDM value at all.

Effort: **0.5–1 day** (was 1.5–2.5). Turns: 2–3. **Projected: $0.3–0.6 off-peak.**

Practical note for this box: `pip` is absent but `uv` is present, so the environment is
`uv venv` + `uv pip install cobaya camb getdist` — the LGPL dependencies stay external,
imported as libraries; our MIT code is never linked into them and any modification we make
to them must be published (we plan none).

**Environment brought up and proven 2026-12-09 (off-peak).** `.venv` on Python 3.13 via
`uv`, then `cobaya 3.6.2 / camb 2.0.5 / getdist 1.7.7` installed successfully. The one
technical risk in this stage was CAMB on Windows: it is Fortran, and a source build needs
gfortran (absent here, no admin). It resolves because **camb 2.0.5 ships a
`py3-none-win_amd64` wheel** — a version-independent tag, so no compiler and no pinning to
one CPython ABI. `cobaya` and `getdist` are pure-Python sdists and build clean.
Verified imports: `cobaya.likelihoods.sn.{pantheonplusshoes,desy5,jla}`,
`cobaya.likelihoods.bao.desi_dr2`.

**First rung of 1b done: our background reproduces CAMB.** `scripts/check_camb_agreement.py`
compares `cosmoviability.models.LCDM` against CAMB for the same flat cosmology
(H0=67.4, ombh2=0.02237, omch2=0.12009, one 0.06 eV neutrino). Measured worst relative
difference over z=0–5: **0.010%** in E(z), **0.001%** in the comoving distance to z=1
(3400.94 vs 3400.96 Mpc). So the null hypothesis is a faithful background, and a later
chi-square will be measuring the model, not a typo. Rerun:
`.venv/Scripts/python.exe scripts/check_camb_agreement.py` (exits 1 on >1% disagreement).

**Theory bridge built and verified 2026-12-10.** `cosmoviability/theory.py` expresses a
model as w(a) and hands it to CAMB via `use_tabulated_w`, so the model and the controls run
through one code path and differ only in the w(a) table — a Δχ² can then never be a
difference of integrators. Ω_m is never a free model parameter: it is derived from
`ombh2/omch2` so a model cannot double-count the matter density. `w0waCDM` is available
natively as the second control.

Verified by `scripts/verify_theory.py` (5 checks, all pass): identity against native CAMB
with w = −1 — E(z) exactly equal, D_C within 1e-6 Mpc, r_drag to 6e-16; convergence with
grid refinement (3.5e-3 → 6.0e-7 for n = 8…128 on HolographicDE c=2); a 1% H0 change moving
D_C by 0.63%; malformed tables refused; densities provably taken from CAMB.

**Estimator verified 2026-12-10.** `cosmoviability/fitkit.py` (χ², analytic M
marginalisation, AIC/BIC) and `scripts/verify_fitkit.py`: injection-recovery gives Ω_m bias
−0.0046 at χ²/dof 0.991; a 5% H0 shift costs Δχ² = 0.00, which *measures* the SNe-only
H0–M degeneracy instead of assuming it; and fitting one extra parameter to 40 true-ΛCDM
mocks gives mean Δχ² 0.786 with 0 of 40 above 3.84, so the statistic is calibrated rather
than permanently silent.

**Data location decided:** Cobaya's `packages_path` is `DESI/` beside the repo on `F:`.
The directory is git-ignored — third-party data keeps its own licence and citation.

The full verification ladder (what each level can and cannot catch, and the three checks
that failed on their first run) is `docs/VERIFICATION.md`.

Remaining for 1b: the **ΛCDM + w0waCDM control fits** on Pantheon+SH0ES + DESI DR2 and the
Δχ²/ΔAIC/ΔBIC report, plus the same fit for HolographicDE through the tabulated-w bridge.

**L2 real-likelihood plumbing verified 2026-12-10** (data in `DESI/`, git-ignored):
`scripts/check_likelihood_plumbing.py` asserts the point counts (Pantheon+SH0ES **1657** in
use of 1701 published after the `zcmb>0.01 | calibrator` mask; DESI DR2 **13** of 13),
reproduces Cobaya's own distances **point by point** (SNe D_A over all 1657 redshifts:
worst relative difference **4.4e-16**; BAO D_A 1.7e-15, H(z) 0.0), and matches Δχ² between
two cosmologies to **5.6e-14**. Reference values at H0=67.4/ombh2=0.02237/omch2=0.12009:
SNe χ² **1494.964**, BAO χ² **28.907**.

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
| 1b likelihoods + null test | next | 0.5–1 d | 0.3–0.6 | — |
| 2 validation | — | 1–2 d | 0.4–0.9 | — |
| 3 refusal logic | — | 0.5–1 d | 0.2–0.5 | — |
| 4 full inference (opt) | — | 4–8 d | 0.8–2.0 | — |
| **narrow slice (0–3)** | | **2.5–4 d** | **$0.9–2.2** | **$0.21 so far** |

Reuse moved the total down, not up: the first estimate assumed we would write data ingest
and a sampler wrapper by hand. Cobaya plus CAMB/CLASS already provide both under LGPL, so
those days are gone. Stage 4 is the only place the old cost survives — not because of code
but because of CPU hours.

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
