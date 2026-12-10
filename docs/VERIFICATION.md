# How we will know this works

The failure mode of scientific code is not an exception — it is a plausible number. Every
check below exists because it *can* come back the wrong way; a check that cannot fail is a
demonstration, not a measurement. Each level below states what it catches, what it cannot
catch, and the measured result as of the date shown.

Run everything with the project venv:

```
.venv/Scripts/python.exe scripts/verify_theory.py
.venv/Scripts/python.exe scripts/verify_fitkit.py
.venv/Scripts/python.exe scripts/check_camb_agreement.py
.venv/Scripts/python.exe tests/test_models.py
```

## The ladder

| level | question | instrument | can it fail? |
|---|---|---|---|
| L0 | is the theory bridge faithful? | `verify_theory.py` (5 checks) | yes — identity against CAMB, convergence with grid refinement |
| L1 | is the estimator unbiased and correctly normalised? | `verify_fitkit.py` (L1, L1b, L2, L3) | yes — bias bounds, χ²/dof, Δχ² calibration |
| L2 | is the *data* plumbing right? | `check_likelihood_plumbing.py` | yes — point counts, per-point D_A/H vs Cobaya, Δχ² |
| L3 | does it reproduce someone else's published fit? | Stage 2 | yes — published value ± published error |
| L4 | what is the false-positive rate on the real data? | mocks drawn from the real data's noise | yes — quantified rate |
| L5 | does the report refuse to over-claim? | negative test on the reporter | yes — a fixture that *must* be refused |

## L0 — theory bridge (DONE, 2026-12-10)

`cosmoviability/theory.py` expresses a model as w(a) and hands it to CAMB via
`use_tabulated_w`, so the model and the controls run through one code path and differ only
in the w(a) table. Five checks in `scripts/verify_theory.py`:

- **V1 identity.** A model whose w(a) is exactly −1, routed through the bridge, must
  reproduce CAMB's own ΛCDM. Measured: E(z) **0.00e+00**, D_C **< 1e-6 Mpc**, r_drag
  **5.8e-16** relative. This is the strongest check available: the correct answer is
  produced independently inside CAMB.
- **V2 convergence.** For HolographicDE (c=2), refining the w(a) table must shrink the
  error against a fine reference: **3.5e-3 → 4.0e-4 → 4.5e-5 → 5.3e-6 → 6.0e-7** for
  n = 8…128. A table sampled in z instead of a would look acceptable at one resolution and
  never converge; this check would catch it.
- **V3 sensitivity.** H0 +1% must move D_C(z=1) by **0.632%** — i.e. the harness is
  measuring, not returning zero.
- **V4 refusal.** Descending a, two samples, a > 1, and mismatched lengths all raise.
  No extrapolation, because an interpolated tail manufactures agreement with data the
  model never addressed.
- **V5 no double-count.** The model's Ω_m is overridden by the CAMB densities (to 1e-12)
  while its own free knob (`c`) is preserved, and Ω_m + Ω_DE0 + Ω_r = 1 to 1e-15. Without
  this a model carrying its own default Ω_m silently outvotes the sampled ombh2/omch2.

## L1 — estimator (DONE, 2026-12-10)

`scripts/verify_fitkit.py`, synthetic SNe (800 points, σ = 0.12 mag) generated from a known
cosmology, fitted back with M marginalised analytically:

- **L1 recovery.** Ω_m bias **−0.0046**, mean χ²/dof **0.991**.
- **L1b degeneracy (a measured fact, not an assumption).** Shifting H0 by 5% and
  re-optimising Ω_m costs Δχ² = **0.00**. SNe alone *cannot* see H0 — M absorbs it. Any H0
  statement therefore needs BAO or CMB, and the report must never quote an H0 from SNe.
- **L2 calibration.** Fitting one extra parameter (constant w) to true-ΛCDM mocks over 40
  realisations: mean Δχ² = **0.786** (χ²₁ has mean 1) and **0 of 40** exceed 3.84 (expect
  ~2). A harness that always answers "no evidence" returns mean 0 and fails this; one that
  double-counts the data returns ~2 and fails it the other way.
- **L3 controls.** Ω_m +20% → Δχ² **+47**; w = −0.8 → Δχ² **+48**; a Mpc→Mpc/h slip in a
  BAO measurement → χ² **4251 vs 0**. AIC/BIC match hand arithmetic, and equal χ² with a
  free extra parameter is penalised (ΔAIC +4, ΔBIC +7).

## L2 — real-likelihood plumbing (DONE, 2026-12-10)

`scripts/check_likelihood_plumbing.py`, on the real likelihoods (data in `DESI/`):

- **Counts.** Pantheon+SH0ES: **1657** points in use out of **1701** published — the SH0ES
  variant masks to `zcmb > 0.01 | is_calibrator`. Both numbers are asserted, so a mask
  change cannot pass as a data change. DESI DR2: **13** of 13.
- **Finite χ² at a fixed cosmology.** SNe **1494.964**, BAO **28.907** (C1) and
  **1478.803 / 33.363** (C2).
- **Point-by-point agreement with Cobaya's own CAMB theory.** SNe D_A over all 1657
  redshifts: worst relative difference **4.4e-16**. BAO D_A **1.7e-15**, H(z) **0.0** over
  the 7 redshifts.
- **Δχ² between two cosmologies: −16.161436 both ways**, relative agreement **5.6e-14**.
  A difference, not an absolute value, because a likelihood may carry cosmology-independent
  normalisation constants — and because `χ²_SN` here *is* the quadratic form
  `d C⁻¹ d` (measured: A = 1494.9641 = −2 log p exactly).

Two traps caught while building it, both of which would have been reported as a
disagreement between pipelines:

1. **The provider kept the previous cosmology.** Cobaya accumulates results inside the
   theory object, so comparing our background against `likes` from the *same* model while
   varying the cosmology tests the provider, not the pipeline. It reported a **3.7%**
   "disagreement" at C2 that was entirely this. Each cosmology now gets its own likelihood
   collection. (Two cosmologies were what exposed it; a single-cosmology test passes
   silently.)
2. **`model.likelihood` iterates names, not objects.** The first version called
   `.get_name()` on a `str`.

`get_size()` returns `None` on these likelihoods, so counts are read from the data arrays
(`len(zcmb)`) rather than trusted from an accessor that answers nothing.

## L3 — reproduce a published result (Stage 2, the real gate)

No new features until this passes. ΛCDM to SNe+BAO must land within the published errors
of a published analysis, and a w0waCDM contour must sit inside a published one. A fit that
misses by many sigma is a bug in the wiring, not a discovery — the burden of proof runs
the other way.

## L4 — false-positive rate on the real data

The L2 calibration test runs on synthetic noise. The version that decides whether a result
is believable re-runs it on **mocks drawn from the real data's own noise and selection**
(SNe redshifts, BAO points and covariances), giving the false-positive rate for the actual
dataset and sample combination. This is what turns "Δχ² = 9" into "Δχ² = 9 against a
distribution whose 95th percentile is 3.8".

## L5 — the refusal layer

The report is a measurement too, and it must be tested for the failure it is there to
prevent. Fixtures that *must* be refused: a sample combination whose Δχ² disagrees with
another combination by more than the quoted error (the DESI evolving-DE significance swings
2.8σ → 4.2σ purely by swapping the SNe sample), a run with no convergence diagnostics, and
a run that would emit a single scalar "verdict". A reporter that never refuses has not been
tested.

## Three of these checks failed on their first run — the failures are the point

Recorded because each one would have made the suite look green while measuring nothing:

1. **A zero denominator reported a catastrophe.** The identity test compared D_C(z=0) —
   exactly 0 — relatively, giving `inf`. Fixed by comparing distances in Mpc absolutely.
2. **The mock generator and the fitter shared the same broken table.** The synthetic
   redshift grid was built as `logspace(-4, …) − 1`, which starts at z = −0.9999 and is
   not ascending; `np.interp` silently returned garbage. Recovery still passed, because
   both sides used it. Fixed with an explicit ascending-grid assertion — the lesson is that
   a self-consistent round trip proves nothing about correctness.
3. **The thresholds were ratios to a noise floor.** The negative controls demanded
   χ² > 10 × χ²_min, i.e. 8450 against a floor of 845, and "failed" while rejecting the
   wrong cosmology at 7σ. χ²_min ≈ dof is irreducible noise; the instrument is Δχ².

## What a pass does not mean

These checks say the machinery is faithful, unbiased and calibrated. They say nothing about
whether the *data* are the right data, whether the covariance is the published one, or
whether the model is interesting. Those are Stage 2/3 questions, and the honest report has
to keep them separate from a χ².
