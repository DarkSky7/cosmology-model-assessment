# Stage 2 - CMB leg: control fits against published contours

**Generated:** 2026-12-13 01:54:24   **wall:** 185 s

**Estimator:** minimisation (Powell -> L-BFGS-B) + finite-difference Hessian, errors marginalised (inverse Hessian).

> **Not a posterior.** No credible interval, no Bayes factor. Evidence needs nested sampling (Stage 4).

> **What the CMB leg is.** Compressed, not full: two *published* gaussian compressions of the Planck-era CMB -- DESI DR2 Eq. A1/A2 on (theta*, omega_b, omega_bc) from arXiv:2503.14738, and Chen-Huang-Wang 2019 Table I on (R, l_A, omega_b), arXiv:1808.05724. A compressed prior marginalises over CMB lensing; it is not a CamSpec likelihood.

> **omega_b h^2 is free here, deliberately.** Only when a CMB prior is present: that prior is what constrains it, so this satisfies the Stage-1b rule that a dataset must never be handed a parameter it cannot see. ns, As and tau stay fixed (they are not constrained by these datasets either).

## Fits

| model | dataset | k | chi2 | dof | chi2/dof | key params |
|---|---|---|---|---|---|---|
| Lambda-CDM | DESI DR2 BAO + CHW 2019 (R,l_A,wb) distance priors | 3 | 14.29 | 26 | 0.550 | H0=68.5222 ± 0.2993; ombh2=0.0225262 ± 0.0001242; omch2=0.118197 ± 0.0006693 |
| w0CDM | DESI DR2 BAO + CHW 2019 (R,l_A,wb) distance priors | 4 | 13.88 | 25 | 0.555 | H0=69.1042 ± 0.9442; ombh2=0.0224929 ± 0.0001353; omch2=0.118642 ± 0.0009541; w=-1.02528 ± 0.03895 |
| w0waCDM | DESI DR2 BAO + CHW 2019 (R,l_A,wb) distance priors | 5 | 6.88 | 24 | 0.287 | H0=64.1084; ombh2=0.0223712 ± 0.0001364; omch2=0.12036 ± 0.001011; w=-0.472858 ± 0.1356; wa=-1.56854 ± 0.4365 |
| Lambda-CDM | DESI DR2 BAO + DESI (theta*,wb,wbc)CMB prior | 3 | 15.23 | 26 | 0.586 | H0=68.3526 ± 0.2975; ombh2=0.0224117 ± 0.000121; omch2=0.117357 ± 0.0006547 |
| w0CDM | DESI DR2 BAO + DESI (theta*,wb,wbc)CMB prior | 4 | 14.72 | 25 | 0.589 | H0=68.9934 ± 1.018; ombh2=0.022373 ± 0.0001322; omch2=0.117844 ± 0.0009747; w=-1.02788 ± 0.04206 |
| w0waCDM | DESI DR2 BAO + DESI (theta*,wb,wbc)CMB prior | 5 | 7.15 | 24 | 0.298 | H0=63.6352; ombh2=0.0222468 ± 0.0001331; omch2=0.119564 ± 0.0009683; w=-0.43623 ± 0.08539; wa=-1.67061 ± 0.3092 |
| Lambda-CDM | Pantheon+ (M marg.) + DESI DR2 BAO + DESI CMB prior | 3 | 1421.02 | 1616 | 0.879 | H0=68.2457 ± 0.2916; ombh2=0.0223905 ± 0.0001202; omch2=0.117588 ± 0.0006449 |
| w0CDM | Pantheon+ (M marg.) + DESI DR2 BAO + DESI CMB prior | 4 | 1420.20 | 1615 | 0.879 | H0=67.7895 ± 0.5776; ombh2=0.0224286 ± 0.0001274; omch2=0.117101 ± 0.000838; w=-0.978303 ± 0.02356 |
| w0waCDM | Pantheon+ (M marg.) + DESI DR2 BAO + DESI CMB prior | 5 | 1413.42 | 1614 | 0.876 | H0=67.4916 ± 0.5882; ombh2=0.0223133 ± 0.000132; omch2=0.118662 ± 0.0009635; w=-0.852821 ± 0.04804; wa=-0.523759 ± 0.1836 |

Omega_m (derived): bao_cmb_chw|lcdm = 0.2997; bao_cmb_chw|w0 = 0.2955; bao_cmb_chw|w0wa = 0.3473; bao_cmb_eu|lcdm = 0.2992; bao_cmb_eu|w0 = 0.2946; bao_cmb_eu|w0wa = 0.3502; pp_bao_cmb_eu|lcdm = 0.3005; pp_bao_cmb_eu|w0 = 0.3036; pp_bao_cmb_eu|w0wa = 0.3095

## Stage 2 criteria (pre-registered, then graded)

| # | criterion | status | numbers |
|---|---|---|---|
| S2.1 | S2.1 Lambda-CDM omega_m within 1.5 sigma of DESI+CMB | **PASS** | 0.2992 vs 0.3027+-0.0036 (-0.98 sigma) |
| S2.2 | S2.1 Lambda-CDM H0 within 1.5 sigma of DESI+CMB | **PASS** | 68.3526 vs 68.1700+-0.2800 (+0.65 sigma) |
| S2.3 | S2.2 w0waCDM omega_m within 1.5 sigma of DESI Eq.24 (published gate) | **PASS** | 0.3502 vs 0.3530+-0.0220 (-0.13 sigma) [reproduced] |
| S2.4 | S2.2 w0waCDM H0 within 1.5 sigma of DESI Eq.24 (published gate) | **PASS** | 63.6352 vs 63.7000+-2.2000 (-0.03 sigma) [reproduced] |
| S2.5 | S2.2 w0waCDM w within 1.5 sigma of DESI Eq.24 (published gate) | **PASS** | -0.4362 vs -0.4300+-0.2200 (-0.03 sigma) [reproduced] |
| S2.6 | S2.2 w0waCDM wa within 1.5 sigma of DESI Eq.24 (published gate) | **PASS** | -1.6706 vs -1.7200+-0.6400 (+0.08 sigma) [reproduced] |
| S2.7 | S2.3 cross-compression agrees on w (<1 combined sigma) | **PASS** | DESI -0.4362+-0.0854 vs CHW -0.4729+-0.1356 (0.23 combined sigma) |
| S2.8 | S2.3 cross-compression agrees on wa (<1 combined sigma) | **PASS** | DESI -1.6706+-0.3092 vs CHW -1.5685+-0.4365 (-0.19 combined sigma) |
| S2.9 | S2.4 w within 2 sigma of DESI Eq.25 (full CMB) | **PASS** | -0.4362 vs -0.4200+-0.2100 (-0.08 sigma) |
| S2.10 | S2.4 wa within 2 sigma of DESI Eq.25 (full CMB) | **PASS** | -1.6706 vs -1.7500+-0.5800 (+0.14 sigma) |
| S2.11 | S2.5 Delta-chi2(LambdaCDM - w0wa) in [4,16] (DESI: 8.0) | **PASS** | 8.08 |

## What this does and does not close

- **Closes** the structural blocker: an SNe/BAO-by-CMB combination now exists in this harness that has a *published* counterpart (DESI DR2 Table V).

- **Does not close** the full-CMB reproduction: our prior is compressed. The residual test of a real CamSpec likelihood is Stage 4 and needs clik-grade machinery or a pure-python CamSpec build.

- Cross-compression (S2.3) is the honest check on the compression itself: two different papers' compressions of the same CMB, fitted through the same harness, must agree. When they do not, the number that says so is in this table.

- The known offset to carry forward: at the Planck best fit our exact l_A is 301.729 against CHW's published 301.471 +- 0.090 (2.86 sigma), while R agrees at -0.05 sigma and DESI's prior agrees at <=1 sigma. Recorded, not fitted away -- it is the most likely source of any CHW-vs-DESI disagreement in S2.3.

## Error scale (diagnostic, NOT graded)

- w: ours 0.085 vs published 0.22 (ratio 0.39)
- wa: ours 0.309 vs published 0.64 (ratio 0.48)

The central values reproduce DESI's published row, but our marginalised errors are roughly **half** theirs. Two structural reasons, stated rather than reconciled: a Hessian ellipse at the best fit is not the marginal of a curved (banana) posterior, and we fix ns/As/tau where DESI vary them. This is the clearest remaining gap to a real posterior and it is Stage 4's job.

## Refused by this report

- bayes_factor
- growth_prediction
- single_combination_verdict
- posterior_credible_interval
- gaussian_error_on_a_flat_or_prior_bounded_parameter

**Self-checks:** 11, **failures:** 0.