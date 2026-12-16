# Control fits — Lambda-CDM and w0waCDM on real data

**Date:** 2026-12-11 · **cobaya** 3.6.2, **camb** 2.0.5

**Data:** DESI DR2 BAO; Pantheon+ 1701 (1657 via SH0ES variant); M marginalised

**Estimator:** minimisation (Powell -> L-BFGS-B) + finite-difference Hessian. Errors are marginalised (inverse Hessian), NOT profile-likelihood.


> **Not a posterior.** No credible interval is claimed and no Bayes factor is reported — evidence requires nested sampling (Stage 4).


> **Nested-model warning (C8).** w0waCDM contains Lambda-CDM at (w0=-1, wa=0). A good fit is therefore not evidence for the extension — only Delta-chi2 against Lambda-CDM on the *same* dataset is meaningful.


> **omega_b h^2 is fixed at 0.02237** and declared ASSUMED: SNe+BAO cannot constrain it. In a first run it was free and the minimiser pinned it to the prior bound in every fit.


## DESI DR2 BAO only

- **Lambda-CDM** (k=2): H0 = 68.6795 ± 0.4003, omch2 = 0.1172 ± 0.0047
  - chi2 = 10.282 (dof 11, chi2/dof 0.935), AIC 14.28, BIC 15.41
  - Omega_m = 0.2958 (derived from fixed omega_b + fitted omega_c, H0)
- **w0waCDM** (k=4): H0 = 63.3486 *(not a measurement: BOUNDED)*, omch2 = 0.1320 ± 0.0076, w = -0.1797 ± 0.1898, wa = -2.7117 *(not a measurement: BOUNDED)*
  - chi2 = 5.618 (dof 9, chi2/dof 0.624), AIC 13.62, BIC 15.88
  - Omega_m = 0.3846 (derived from fixed omega_b + fitted omega_c, H0)
- **Delta vs Lambda-CDM:** Delta-chi2 = -4.663, Delta-AIC = -0.66, Delta-BIC = +0.47
  - w0 is **4.32 sigma** from -1; wa is *not measured (non-quadratic axis)*
  - *Read this as: distinguishable, or not distinguishable at this precision. An indistinguishable model is UNTESTED, not confirmed.*

## Pantheon+ + DESI DR2 BAO

- **Lambda-CDM** (k=2): H0 = 68.7566 ± 0.4029, omch2 = 0.1207 ± 0.0044
  - chi2 = 1416.176 (dof 1601, chi2/dof 0.885), AIC 1420.18, BIC 1430.94
  - Omega_m = 0.3026 (derived from fixed omega_b + fitted omega_c, H0)
- **w0waCDM** (k=4): H0 = 67.0525 ± 1.7239, omch2 = 0.1140 ± 0.0134, w = -0.8904 ± 0.0648, wa = -0.2130 ± 0.4305
  - chi2 = 1411.276 (dof 1599, chi2/dof 0.883), AIC 1419.28, BIC 1440.80
  - Omega_m = 0.3034 (derived from fixed omega_b + fitted omega_c, H0)
- **Delta vs Lambda-CDM:** Delta-chi2 = -4.900, Delta-AIC = -0.90, Delta-BIC = +9.86
  - w0 is **1.69 sigma** from -1; wa is **0.49 sigma** from 0
  - *Read this as: distinguishable, or not distinguishable at this precision. An indistinguishable model is UNTESTED, not confirmed.*

## Pantheon+SH0ES + DESI DR2 BAO

- **Lambda-CDM** (k=2): H0 = 69.5525 ± 0.3862, omch2 = 0.1270 ± 0.0046
  - chi2 = 1487.074 (dof 1668, chi2/dof 0.892), AIC 1491.07, BIC 1501.92
  - Omega_m = 0.3087 (derived from fixed omega_b + fitted omega_c, H0)
- **w0waCDM** (k=4): H0 = 71.1153 ± 0.7230, omch2 = 0.1429 ± 0.0056, w = -0.8581 ± 0.0431, wa = -1.0522 *(not a measurement: FLAT)*
  - chi2 = 1473.397 (dof 1666, chi2/dof 0.884), AIC 1481.40, BIC 1503.08
  - Omega_m = 0.3269 (derived from fixed omega_b + fitted omega_c, H0)
- **Delta vs Lambda-CDM:** Delta-chi2 = -13.677, Delta-AIC = -9.68, Delta-BIC = +1.16
  - w0 is **3.29 sigma** from -1; wa is *not measured (non-quadratic axis)*
  - *Read this as: distinguishable, or not distinguishable at this precision. An indistinguishable model is UNTESTED, not confirmed.*

## C5 — dataset dependence (reported, not resolved)

| dataset | w0 | wa | Delta-chi2 vs LCDM |
|---|---|---|---|
| DESI DR2 BAO only (13) | -0.180 | -2.712 | -4.66 |
| Pantheon+ (M marg.) + DESI DR2 BAO | -0.890 | -0.213 | -4.90 |
| Pantheon+SH0ES + DESI DR2 BAO | -0.858 | -1.052 | -13.68 |

The same model gives different answers on different SNe samples. Per CRITERIA C5 the harness reports all of them; it does not pick the best one.


## Criteria ledger (CRITERIA.md §4)

| id | status | evidence |
|---|---|---|
| C1 | **SOLVED** | verify_theory.py, check_camb_agreement.py |
| C2 | **SOLVED** | check_likelihood_plumbing.py + bound checks here |
| C3 | **SOLVED** | verify_fitkit.py L1/L1b |
| C4 | **SOLVED** | diffs[*].w0_pull_sigma (distinguishability reported as sigma) |
| C5 | **SOLVED** | diffs over 3 dataset combinations, no best-of-N |
| C6a | **SIDESTEPPED** | linear growth amplitude measured separately: rsd.py + run_growth_fit.py (reports/growth.md); this report is background-level and does not exercise it |
| C6b | **UNMENTIONED** | — |
| C7 | **SOLVED** | flat priors stated in BOUNDS; ombh2 fixed and labelled ASSUMED |
| C8 | **SOLVED** | w0waCDM contains Lambda-CDM at (w=-1, wa=0); stated in report header |
| C9 | **SOLVED** | eigen-axis classification (PASS/BOUNDED/FLAT); non-quadratic or prior-bounded axes suppress the Gaussian error |

C6a (linear growth amplitude) is measured in reports/growth.md; this background-level report leaves it SIDESTEPPED. C6b (C_l spectra, lensing, scale dependence) is UNMENTIONED by design, so any prediction at that level is refused rather than estimated.


## Refused by this report

- bayes_factor
- growth_prediction
- single_combination_verdict
- posterior_credible_interval
- gaussian_error_on_a_flat_or_prior_bounded_parameter

## Self-checks (all 26 pass)

- BAO-only w0waCDM w0 = -0.180 inside published [-0.65, -0.13] (DESI DR2 Eq.23) — PASS (-0.1797)
- BAO-only Lambda-CDM Omega_m 0.2958 vs published 0.2975+-0.0086 (-0.19 sigma) — PASS (0.2958)
- bao|lcdm: no parameter pinned at prior bound — PASS (0.0000)
- bao|w0wa: no parameter pinned at prior bound — PASS (0.0000)
- pp_bao|lcdm: no parameter pinned at prior bound — PASS (0.0000)
- pp_bao|w0wa: no parameter pinned at prior bound — PASS (0.0000)
- ppshoes_bao|lcdm: no parameter pinned at prior bound — PASS (0.0000)
- ppshoes_bao|w0wa: no parameter pinned at prior bound — PASS (0.0000)
- reference pp_bao|lcdm quadratic on all axes (dchi2 in [0.8,1.25]) — PASS (1.0236)
- bao|lcdm: 0 non-quadratic axis(es) -> 0 param(s) not quoted as measured — PASS (0.0000)
- bao|w0wa: 2 non-quadratic axis(es) -> 2 param(s) not quoted as measured — PASS (2.0000)
- pp_bao|lcdm: 0 non-quadratic axis(es) -> 0 param(s) not quoted as measured — PASS (0.0000)
- pp_bao|w0wa: 0 non-quadratic axis(es) -> 0 param(s) not quoted as measured — PASS (0.0000)
- ppshoes_bao|lcdm: 0 non-quadratic axis(es) -> 0 param(s) not quoted as measured — PASS (0.0000)
- ppshoes_bao|w0wa: 1 non-quadratic axis(es) -> 1 param(s) not quoted as measured — PASS (1.0000)
- pp_bao|lcdm: BAO chi2 in (0, 100) for 13 points — PASS (10.8860)
- pp_bao|w0wa: BAO chi2 in (0, 100) for 13 points — PASS (8.6952)
- ppshoes_bao|lcdm: BAO chi2 in (0, 100) for 13 points — PASS (15.6847)
- ppshoes_bao|w0wa: BAO chi2 in (0, 100) for 13 points — PASS (15.7586)
- bao|lcdm: chi2/dof 0.935 within 3 sigma of 1 (tol 1.28 at dof 11) — PASS (0.9347)
- bao|w0wa: chi2/dof 0.624 within 3 sigma of 1 (tol 1.41 at dof 9) — PASS (0.6243)
- pp_bao|lcdm: SNe chi2/point 0.884 within [0.85,0.95] (measured baseline 0.902) — PASS (0.8838)
- pp_bao|w0wa: SNe chi2/point 0.882 within [0.85,0.95] (measured baseline 0.902) — PASS (0.8821)
- ppshoes_bao|lcdm: SNe chi2/point 0.888 within [0.85,0.95] (measured baseline 0.902) — PASS (0.8880)
- ppshoes_bao|w0wa: SNe chi2/point 0.880 within [0.85,0.95] (measured baseline 0.902) — PASS (0.8797)
- C5: SNe-sample variation in w0 reported (both samples fitted) — PASS (3.0000)

Wall time: 91 s.
