# HolographicDE (c) on the real likelihoods — first non-CAMB-native fit

**Date:** 2026-12-16 · **model** Li (2004) event-horizon holographic dark energy, flat · **knob** c · **theory** `cosmoviability.cobaya_theory.TabulatedW` (w(a) table per point, `dark_energy_model: ppf`) · **wall** 22.4 s

Fit protocol, data (`DESI/`, git-ignored) and fixed parameters are the
Stage-1b controls' own (`run_fit.fit`, `builder` swapped). **ombh2 h^2 =** 
0.02237 fixed and ASSUMED. **Prior:** c uniform in [0.2, 5], start 1.0.

## Results

| dataset | k | chi2_min | dof | chi2/dof | c | Delta-chi2 | Delta-AIC | Delta-BIC |
|---|---|---|---|---|---|---|---|---|
| bao | 3 | 10.030 | 10 | 1.003 | 0.9321 +- 0.1490 | +0.251 | -1.75 | -2.31 |
| pp_bao | 3 | 1412.715 | 1600 | 0.883 | 0.9894 +- 0.0770 | +3.461 | +1.46 | -3.92 |

Delta = control minus model, so **positive** means the model fits better.

### bao — DESI DR2 BAO only (13)

- **H0** = 64.526471 +- not a measurement  (NOT A MEASUREMENT (FLAT along its principal axis))
- **omch2** = 0.090334 +- 0.009235
- **c** = 0.932136 +- 0.149011
- Omega_m = 0.2707 (from H0, omch2, ombh2)
- per-likelihood chi2: {"bao.desi_dr2": 10.030390596692683}
- unreliable axes: {"H0": "FLAT"}

### pp_bao — Pantheon+ (M marg.) + DESI DR2 BAO

- **H0** = 63.691416 +- 1.131104
- **omch2** = 0.087384 +- 0.006383
- **c** = 0.989392 +- 0.076996
- Omega_m = 0.2706 (from H0, omch2, ombh2)
- per-likelihood chi2: {"sn.pantheonplus": 1402.5472855408807, "bao.desi_dr2": 10.167519602910728}

## What this does NOT say

- No sampled posterior (Stage 4), so no credible interval and no error bar on
  anything flagged unreliable; the sigmas above are marginalised inverse-Hessian
  errors and nothing more.
- No Bayes factor: that needs nested sampling, and this family does not contain
  Lambda-CDM (w -> -1/3 as c grows; c = 1 is Lambda-CDM only in the DE-saturated
  limit), so Delta-chi2/Delta-AIC/Delta-BIC against the control is the honest
  comparison available here.
- No viability verdict: C6b (lensing, C_ell spectra, scale dependence) is
  UNMENTIONED, and the ledger is unchanged by this report.

