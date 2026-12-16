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

## Stage 1b — data ingest + null test  ✅ done 2026-12-11  (revised down: reuse, don't reinvent)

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

## Stage 1b close-out — control fits on real data (2026-12-11)

`scripts/run_fit.py` — ΛCDM and w0waCDM through the real Pantheon+ / DESI DR2
likelihoods, three dataset combinations, **26 self-checks, all pass**;
`reports/control_fits.{md,json}`. 72 s wall for six fits.

**The two published anchors — this is the L3 gate in miniature:**

- BAO-only flat ΛCDM: **Ω_m = 0.2958** vs published **0.2975 ± 0.0086**
  (DESI DR2 Results II, arXiv:2503.14738 Eq. 17) → **−0.19σ**. Reproduces someone
  else's fit within its error.
- BAO-only w0waCDM: **w0 = −0.180**, inside the published interval
  [−0.65, −0.13] (Eq. 23). Weaker anchor: their number is a marginalised posterior
  on a flat banana, ours is a best-fit point on the same banana.

**Δχ² of w0waCDM vs ΛCDM, same dataset (the only comparison a nested model is
entitled to):**

- Pantheon+ + BAO: Δχ² **−4.90**, ΔAIC −0.90, **ΔBIC +9.86** → no model-selection
  preference once 2 extra parameters are paid for.
- Pantheon+SH0ES + BAO: Δχ² **−13.68**, ΔAIC −9.68, **ΔBIC +1.16**.
- The SNe sample alone moves the preference by a factor ~3 — the fleet's C5 rule
  (report every combination, never the best) reproduced from our own harness.

**Three lessons that cost a run each, recorded so they are not re-learned:**

1. **Never hand a background-only dataset a parameter it cannot see.** ω_b h² was
   freed; the minimiser pinned it to the prior bound (0.028) in *every* fit and used
   it to reconcile H0 = 73.4 with BAO (BAO χ² came out 11 for 13 points — over-fit
   by an unphysical direction). Now fixed at 0.02237 and labelled ASSUMED.
2. **A Δχ² = 1 test must be run along covariance *eigenvectors*, not one parameter
   at a time.** The Hessian gives the marginalised covariance; moving a single
   parameter with the others held fixed is the *conditional* direction, and for
   correlated parameters the two differ by 1/(1−ρ²). The first version "failed" at
   Δχ² = 18 while being correct.
3. **χ²/dof has no textbook value.** Its spread is √(2/dof): at dof = 9, 0.62 is
   within 1σ; for Pantheon+ the reference point in
   `check_likelihood_plumbing.py` gives 1494.964/1657 = **0.902 before any
   fitting**, so χ²/dof < 1 is a property of that covariance, not a failed fit.

**New refusal, discovered by the tool itself:** a parameter whose 1σ step exits the
prior box, or whose principal axis is non-quadratic, is **not quoted as a
measurement** — it is reported as bounded or unmeasured. This is why DESI publishes
`wa < −1.34` rather than an error bar for BAO alone; our harness now reaches that
conclusion on its own (BAO-only w0waCDM flags 2 parameters this way, and
Pantheon+SH0ES w0waCDM flags wa).

**Stage 3 is now specified:** `docs/CRITERIA.md` — pre-registered criteria C1–C9,
the SOLVED/SIDESTEPPED/ASSUMED/UNMENTIONED/FAILED ledger (adopted with attribution
from Loader–Oppenheim–Osborne, CC-BY-4.0), the arXiv/data-version discipline, and
the machine-readable `criteria.json` schema. `run_fit.py` already emits that ledger.

## Stage 2 — validation against published results  ✅ CLOSED 2026-12-12

The harness is worthless until it reproduces someone else's numbers. Closed by adding
compressed CMB (DESI DR2 Eq. A1/A2 and Chen-Huang-Wang 2019) — see
`reports/stage2_cmb.md`, 11/11 checks:

- **BAO + CMB, w0waCDM vs DESI DR2 Table V:** w0 = −0.4362 (published −0.43 ± 0.22),
  wa = −1.6706 (−1.72 ± 0.64), H0 = 63.64 (63.7 +1.7/−2.2), Ω_m = 0.3502 (0.353 ± 0.022)
- **Δχ²(ΛCDM − w0wa) = 8.08** against DESI's published 8.0 for the same combination
- **Cross-compression:** the two independent CMB compressions agree on w0/wa at 0.23/0.19
  combined σ
- **Open, and stated as such:** our marginalised errors are ~half DESI's (0.085 vs 0.22;
  0.309 vs 0.64). Whether that is Gaussianisation or model content is what the posterior
  sampling below measures.

## Stage 2b — posterior sampling (error-scale gap)  2026-12-12

Same model and likelihoods, sampled instead of approximated: 6 independent Metropolis
chains, Cobaya, proposal seeded from a fresh Hessian at the best fit (a diagonal proposal
accepted only 4–9% of steps; the full covmat gets 25–33%). Deliverable
`reports/mcmc_posterior.md`: posterior marginals, cross-chain R−1, ESS, and the measured
widening against the Hessian ellipse. This is the check that decides whether Stage 2's
σ was the wrong object or the wrong model — the answer is recorded whether it is
flattering or not.

Effort: **0.5 day**. The lesson worth keeping: sample the posterior before defending a
Hessian, because "our error bar is half the published one" is a measurement, not a
nuisance.

## Stage 3 — refusal logic and the honest report  ✅ IMPLEMENTED 2026-12-12

Encoding what the tool must *not* say, as executable code rather than prose:

- `cosmoviability/refusals.py` — closed sets for criteria (C1–C9), statuses, verdicts and
  refusals (each refusal carries its reason); `validate_ledger()` and
  `scan_report_text()` return violation *messages*, never bare booleans.
- `scripts/build_criteria.py` — builds `reports/criteria.json`, computes C5/C7/C9 from
  data, validates the ledger, scans every shipped report, and exits non-zero on any
  violation. It also checks that each report's own refusal bullets are names in the closed
  set — that check immediately caught real drift: reports emitted `single_dataset_verdict`
  where the spec says `single_combination_verdict`.
- `tests/test_refusals.py` — 22 negative tests, six of them mutations of our own ledger.

The load-bearing row is **C6 UNMENTIONED** (no perturbation sector → growth/CMB prediction
refused), which forces the verdict to `no_verdict_criterion_unmentioned`. That is the spec
refusing to let this harness over-claim even about itself.

Effort: **0.5 day** as projected.

## Stage 4 (optional) — full inference: Cobaya/CLASS + nested sampling

Only once 1b–3 are green. Replaces the tabulated-H approximation with a real `Theory`
class, adds MCMC and dynesty evidence. Effort: **4–8 days**, and the cost shifts from
tokens to **machine time**: ~17–85 CPU-hours per converged 6–8 parameter chain, 2–6 h
wall per assessment (6–20 h with evidence). On this box that is overnight, not
interactive.

Turns: 4–8. **Projected: $0.8–2.0** tokens, plus local compute (electricity, not tokens).

## Stage 5 — growth sector (f·σ8), the cheapest needle into C6   ✅ 2026-12-14

Not a numbered stage in the original plan: it is the first observable that touches
**C6 (perturbation sector)**, which until now was UNMENTIONED by design and forced the
verdict to `no_verdict_criterion_unmentioned`. Chosen over the alternative proposal
(amplituhedron / positive-geometry forms) because it reuses everything in place —
see `docs/AMPLITUHEDRON-ASSESSMENT.md` for that survey and its (measured) dead ends.

What was added: `cosmoviability/rsd.py`, the growth axis in `cosmoviability/theory.py`
(f·σ8 on the *same* CAMB run as the background), `scripts/verify_growth.py` (6 checks),
`scripts/run_growth_fit.py` → `reports/growth.md`, and the 63-point dataset in
`data/rsd/kp2018_fsigma8.csv`, machine-extracted from the publisher's PDF by
`scripts/extract_rsd_table.py`.

**Published anchors reproduced** (Kazantzidis & Perivolaropoulos 2018, arXiv:1803.01337v4):

- ΛCDM best fit **Ω_m = 0.2739 (+0.0371/−0.0335), σ8 = 0.7794** against their
  **0.28 / 0.78**
- tension with Planck15 **6.06 → 1.69 σ** on full → 20 most recent points; theirs
  4.97 → 0.94 σ (different σ-distance convention, ours is √(ΔᵀC⁻¹Δ); both reported)
- χ²/dof = 0.51 — error bars are larger than the scatter, which is the same conclusion
  the source paper reaches and is *why* this is an anchor, not a precision measurement

**Growth alone does not constrain (w0, wa)**: 13 of 25 grid points sit within Δχ² < 1
and ΛCDM is at Δχ² = 0.80 inside that grid. A single (w0,wa) pair from this dataset would
be manufactured.

**Three traps this leg cost, each measured**

1. **The growth equation needs its source term.** `D'' + (2 + dlnE/dlna) D' = 0` has no
   growing mode: the first oracle returned a smooth D(z) and f(0) = 0.18 against a true
   0.53. With `− (3/2) Ω_m(a) D` restored, CAMB agrees to **0.18%** and γ(z=0) = 0.553.
2. **CAMB's redshift order.** `camb/model.py` does `sorted(redshifts, reverse=True)` and
   then prints *"re-sorted (earliest first)"*. The arrays are **descending in z**. An
   ascending axis was silently right only for the middle element of a 3-z run; the axis
   is now read from `results.Params.Transfer.PK_redshifts`, never recomputed.
3. **A published table is not a published dataset.** A web extraction returned a *summary*
   of Table II, and an arXiv ID recalled from memory (1801.00745) was a quantum-crypto
   paper. The table is now parsed from the PDF with count/continuity/spot-value assertions
   and a checksum.

**C6 is NOT closed and must not be upgraded on this evidence.** Linear growth amplitude
only: no lensing, no C_ℓ spectra, no scale dependence. The honest move is a spec split
(C6a measured, C6b UNMENTIONED), which touches the machine-validated `refusals.py` ledger
and is therefore a deliberate decision, not a side effect of this stage.

Effort: ~0.5 day. **Spent: $0.10 off-peak** (`scripts/spend.py --days 1`, measured —
this session, including the assessment conversation that produced the go-ahead).

## Stage 5b — C6 split into C6a (measured) / C6b (UNMENTIONED)   ✅ 2026-12-15

The deliberate, tested spec change Stage 5 left as Mike's call. On his go-ahead:

- `cosmoviability/refusals.py`: closed set now carries **C6a** (linear growth amplitude,
  instrument `rsd.py` + `run_growth_fit.py`) and **C6b** (C_ℓ spectra, lensing, scale
  dependence, instrument: declared perturbation sector). `build_ledger(..., growth=...)`
  marks C6a SOLVED only when a measured growth record is supplied — without one it stays
  UNMENTIONED, so the split cannot become a free upgrade. `growth_prediction` refusal
  reason rewritten to say what is computed (C6a) and what is refused (C6b).
- `scripts/build_criteria.py` feeds `reports/growth.json` in and scans `growth.md` too.
- `run_fit.py` (control fits, background-level) marks C6a SIDESTEPPED, C6b UNMENTIONED;
  `run_growth_fit.py` report section retitled; `rsd.py` docstring, `synthetic.py`,
  `measures.py`, `ingest_fitness.py` (C6a harness-level, C6b per candidate) follow.
- `tests/test_refusals.py`: 4 new tests (C6 absent from the closed set, C6a not claimed
  without a record, a growth record solves C6a while the verdict stays forced, a positive
  verdict with C6b UNMENTIONED is rejected). **87 pass** (was 83).
- Regenerated: `control_fits.{md,json}` (26 self-checks pass), `growth.{md,json}`,
  `criteria.json` → **LEDGER VALID, REPORTS CLEAN**.

Ledger now: C1–C5, **C6a**, C7–C9 SOLVED; **C6b UNMENTIONED**; verdict still
`no_verdict_criterion_unmentioned` (C6b is the row that forces it).

## Stage 5c — second, modern growth dataset: DESI DR1 full-shape   ✅ 2026-12-15

`data/rsd/desi_dr1_fsigma8.csv` — the f·σ8 entry of the ShapeFit+BAO compressed datavector
from **DESI 2024 V, arXiv:2411.12021v5, Appendix A**, parsed from the PDF by
`scripts/extract_desi_rsd_table.py` (6-row count, tracer order, spot values and ascending z
asserted; sha in the header). Loader `rsd.load_desi_dr1()` (6 bins, BGS→QSO). `run_growth_fit.py`
fits it in the same harness; `reports/growth.md` has a "Second dataset" section.

Measured: **Ω_m = 0.309 (+0.137/−0.092), σ8 = 0.829, χ²/dof = 1.08, Planck15 tension
0.09σ**. Anchor: DESI's own ΛCDM numbers from the same paper are Ω_m = 0.296 ± 0.010,
σ8 = 0.841 ± 0.034 (full-modelling + BAO; a different estimator) — ours sit 1.3σ and
0.3σ away, the order-of-magnitude check passing. Caveats carried in the CSV header: only
the published covariance's diagonal (bins are correlated), f·σ8 is the ShapeFit-compressed
parameter (s8 convention, Eq. 4.10), no AP fiducial correction. Tests: 88 pass (+1 for the
loader). Ledger rebuilt: C6a evidence now names both datasets; verdict unchanged.

---

## Stage 5d — Cobaya wrapper for non-CAMB-native models   ✅ 2026-12-16

The queue's bottleneck was that nothing but CAMB-native models could sit in front of
the likelihoods: `theory.from_model` fed `verify_growth.py`, never a fit.
`cosmoviability/cobaya_theory.py` adds `TabulatedW`, a subclass of Cobaya's own
`camb` theory that overrides ONE method (`set`) to hand CAMB the model's w(a) table
via `set_dark_energy(use_tabulated_w=True, …)` — the same call the rung-0 bridge
makes, so the fit path and the validation path cannot drift. Products (`Hubble`,
`angular_diameter_distance`, derived `rdrag`), parameter translation and bookkeeping
are inherited untouched, which is what makes a Δχ² against the controls meaningful.

Checks: `scripts/verify_tabulated_theory.py`, 17 checks, all measured —

- **W1 identity**: `model="LCDM"` (w(a) ≡ −1) through the wrapper reproduces native
  CAMB exactly: D_A 0.0e+00, H 0.0e+00, rdrag rel 8.3e-15, SNe χ² 1403.754300 and
  BAO χ² 28.906710 identical to 6 decimals.
- **W2 same path**: wrapper(HolographicDE, c=2) vs `theory.from_model` → D_A 1.3e-10,
  H 0.0e+00, rdrag rel 1.45e-6 (Cobaya's camb sets recombination accuracy slightly
  differently than `_base_params`; 2e-4 Mpc, irrelevant to distances).
- **W3 sensitivity**: c = 3 vs c = 2 moves the BAO χ² by 553.6 and D_A by 2.6%
  (a knob that is declared but never read would fail here).
- **W4 crossing**: c = 0.8 (w(0) = −1.023) evaluates, χ² = 35.159 — the `ppf` default
  is required, the fluid DE refuses a crossing table.
- **W5 no double-count**: the wrapper's w(0) = −0.609196 equals the prediction from
  CAMB's densities to 1e-9 and differs from the model's own Ω_m=0.20 default by 2.2e-2.
- **W6 refusal**: an unknown model name raises `ValueError` at setup.
- **W7 χ² delta**: wrapper(LCDM) − native(LCDM) = 0.0 and −1.6e-12 in two cosmologies.

Three things this cost, each a trap for the next person who writes a Cobaya theory:

1. **`get_can_support_params()` must list the model's knobs.** Without it Cobaya
   refuses the run with *"Could not find anything to use input parameter(s) {'c'}"* —
   a declared parameter nobody claims is dead.
2. **`params_values_dict` does NOT contain them.** Measured: the dict holds
   `H0, mnu, ombh2, omch2, tau` only; the knob must come from
   `self.provider.get_param("c")`, and `state["params"]` has the same narrow list.
3. **Cobaya components take ONE positional info dict** (`TabulatedW({"model": …})`),
   not keyword arguments — the standalone-unit-test path.

Cost: ~4 s per likelihood evaluation path including SNe (1657 z) + BAO, i.e. the
wrapper adds nothing measurable to the fit budget. Tests: 96 pass (+8 wrapper tests).

**First fit through it — HolographicDE (c), 2026-12-16.** `scripts/run_model_fit.py`
imports `run_fit.fit` and swaps only the `builder`, so minimiser, Hessian ladder and the
PASS/BOUNDED/FLAT classification are the controls' own code. k=3 (H0, omch2, c) vs the
ΛCDM control's k=2, prior c ∈ [0.2, 5] uniform (a stated choice), ombh2 h² = 0.02237
fixed. `reports/holographic_de.{md,json}`:

- **DESI DR2 BAO only (13)**: χ² 10.030 (dof 10), c = 0.932 ± 0.149, Ω_m = 0.2707,
  H0 FLAGGED FLAT (not quoted); Δχ² = +0.251, ΔAIC −1.75, ΔBIC −2.31 vs the control.
- **Pantheon+ (M marginalised) + DESI DR2 BAO (1603)**: χ² 1412.715 (dof 1600,
  χ²/dof 0.883), H0 = 63.69 ± 1.13, omch2 = 0.0874 ± 0.0064, **c = 0.989 ± 0.077**,
  Ω_m = 0.2706; Δχ² = +3.461, ΔAIC +1.46, ΔBIC −3.92.

Read that honestly: c sits within 0.15σ of 1, and in this family c = 1 is *not* ΛCDM
(w(0) = −0.887 at Ω_DE = 0.685) — so the one-parameter model lands near the data's
preferred expansion rate without buying a decisive improvement: Δχ² of 3.5 for one extra
parameter is ΔAIC +1.5 and ΔBIC −3.9. No verdict follows from it (C6b unmentioned), and
no sampled posterior exists yet — the sigmas are inverse-Hessian, not credible intervals.

**A bug this fit found, worth carrying:** the first run returned an IDENTICAL χ² at
c = 0.5, 1, 2 and 3, and the optimiser walked to the prior edge on a surface that was
flat by accident. Cause: Cobaya caches a theory state on the *params the component is
assigned*, and `c` reaches the wrapper via `provider.get_param` rather than through
`params_values_dict`, so neither the wrapper's own state cache nor its helper's
(`CambTransfers`) was keyed on it. Fixed by overriding `check_cache_and_compute` to clear
both caches when the knob values move; verify check **W3b** now pins it (one model
instance, χ² at c=1 1535.944 vs c=2 2414.670, and c=1 again reproduces 1535.944 exactly).
Every earlier wrapper check built a fresh model per point, which is exactly why none of
them could see it.

**Enqueued and ingested (2026-12-16).** The implementation existing was not the same as the
candidate existing: `holographic_de` was missing from the queue entirely. Now:

- `data/queue-seeds.json` carries the source paper **hep-th/0403127** ("A Model of
  Holographic Dark Energy", Li 2004, Phys.Lett. B603:1) — verified against the live arXiv
  API by `refresh_queue.py`'s `expect`-in-title gate before it was stored, so the citation
  is not from memory. Its abstract predicts w = −0.90 today at Ω_DE = 0.73; our c = 1
  evaluation gives w(0) = −0.887 at Ω_DE = 0.685, the same statement at our densities.
- the candidate row declares `is_nested_in_lcdm: false` (this family does not contain
  ΛCDM at any finite c), `declares_perturbations: false`, `n_free_params: 3` = the fitted
  set (H0, omch2, c).
- `scripts/ingest_fitness.py` gained `ingest_model_fits()`: one report per
  non-CAMB-native model (`reports/<slug>.json`, slug inside), same rules as the controls —
  deltas recomputed from the raw fits and cross-checked against the report block to 1e-9
  (14 checks, all PASS), C9 honoured (a flagged σ becomes a `refused` row), DIC recorded
  `unavailable` because there is no sampled posterior. New registry ids
  `holographic_c` / `sigma_holographic_c` (outcome, combo-scoped).
- queue state: `evaluated` 4, `deferred` 15. Store: 18 configuration entities, 143
  dimensions, 75 eligible; `sufficient: marginal` (4 independent candidates).

Three things this ingest fixed, each a real defect rather than a preference:

1. **A registry direction that contradicted every stored value.** `delta_chi2_vs_lcdm` was
   `higher_better` while every row (and `synthetic.py`) stores MODEL − LCDM, so negative =
   better. Direction corrected to `lower_better`; the id is stable, the direction was not.
2. **Entities invented on combinations a candidate was never fitted to.** The
   `sigma_ratio_vs_published` = `not_applicable` loop walked EVERY combination in the
   store, so the fourth candidate got rows (and thus entities) on six combinations it has
   no measurement on — which made the sufficiency text claim 4 complete cases where there
   were 3. The loop now visits only combinations the candidate was measured on, and
   deletes stale rows so the store heals on the next ingest.
3. **A sufficiency sentence that went stale the moment n reached 4.** It read "rests on
   n=4 points — below the 4 complete cases information_loss() needs". `_sufficiency()` now
   states, per combination, where a loss number is computable. Honest answer at present:
   **nowhere** — `bao` and `pp_bao` have 3 candidates each (lcdm, w0wa_cpl, holographic_de;
   w0_const was only fitted on the compressed-CMB combinations), so the loss panel is
   still empty. The cheapest way to fill it is to fit w0CDM on `bao`/`pp_bao` (2 fits,
   ~20 s) or thawing-quintessence next.

---

## Queue triage — "a paper is not a candidate", enforced (2026-12-16)

`docs/SPACE.md` declares the invariant; the discovery keyword rule was violating it. Of the
15 `deferred` candidates, **12 were not model specifications**: reviews, reanalyses of
w0waCDM, forecasting studies, and constraints papers on the axion-EDE model defined
elsewhere. Counting them as "the queue" overstated coverage by 5x.

`scripts/triage_queue.py` + `data/queue-triage.json` (decisions made from the stored
*abstract*, one reason each, recorded in the candidate's `notes` and `last_error`):

| kept as model specs (deferred, reviewed family) | why |
|---|---|
| **2504.15190** thawing quintessence, curved background (quintessence) | explicit w(a) forms + a realistic scalar field; background-carryable through the tabulated-w bridge (curvature part would have to be dropped and said out loud). **Next implementation target.** |
| **2507.03743** bimetric gravity (modified_gravity) | a definite H(z), but set by bimetric parameters — not a w(a) table; needs its own knob set. |
| **0708.1817** CPL + `w0+wa z/(1+z)^2` with Ω_k (parametrisation_study) | a genuine non-CPL w(z), but the harness's theory block is flat (Ω_k is sampled nowhere) and its data are the 2007 Gold+ESSENCE sets. Lowest priority. |

Refused, with the reason attached: 2504.04417 (BAO-bin reanalysis of w0waCDM), 2606.21826
(review), 2404.18579 (w0waCDM + pre-recombination H0 resolutions), 2606.19090 / 2505.08051 /
2507.23355 (constraints on axion EDE — no new spec, and EDE is pre-recombination physics a
background-only w(a) harness cannot represent), 2412.12905 (Ω_m-tension/systematics
analysis), 2405.03933 (parametrisation critique), 1503.07690 (void-counting forecast),
2108.06089 (an *ensemble* of thawing k-essence models, not one spec — its own output is a
relation between w0 and wa), astro-ph/0611775 (2006 parametrisation comparison), 2604.03756
(LCDM/w0CDM/w0waCDM with A_L, Planck PR3 vs PR4).

Queue after triage: **evaluated 4, deferred 3, refused 12**. The triage script refuses to
run at all if any non-evaluated candidate has no decision, so a future discovery run cannot
silently leave un-reviewed rows in the queue.

---

## Running total (token spend, off-peak)

| stage | status | effort | projected $ | actual $ |
|---|---|---|---|---|
| 0 estimate | done | — | 0.01 | 0.009 |
| 1a model layer | done | 0.5 d | 0.15 | 0.20 |
| 1b likelihoods + null test | done | 0.5–1 d | 0.3–0.6 | — |
| 2 validation | partly | 1–2 d | 0.4–0.9 | — |
| 3 refusal logic | — | 0.5–1 d | 0.2–0.5 | — |
| 4 full inference (opt) | — | 4–8 d | 0.8–2.0 | — |
| 5 growth sector (f·σ8) | done 12-14 | 0.5 d | — | 0.10 |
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
