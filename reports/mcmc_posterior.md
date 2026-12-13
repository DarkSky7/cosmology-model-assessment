# Posterior sampling: does the error-scale gap close?

**Chains:** `F:\Documents\GitHub\cosmology-model-assessment\chains\combined\cmb_mcmc_all` (18900 samples after discarding the first 30%)

**Same model, same likelihoods as `reports/stage2_cmb.md`** — DESI DR2 BAO + the DESI (theta*, wb, wbc) CMB prior, w0waCDM. The only change is that the posterior is now sampled (Cobaya Metropolis-Hastings, multiple chains) instead of approximated by a Hessian at the best fit.

## Marginals

| parameter | posterior mean | sigma | 68% interval |
|---|---|---|---|
| ombh2 | 0.02224 | 0.00014 | [0.02211, 0.02238] |
| H0 | 63.83983 | 1.85311 | [61.93888, 65.75861] |
| omch2 | 0.11957 | 0.00101 | [0.11857, 0.12056] |
| w | -0.44482 | 0.21232 | [-0.66609, -0.21735] |
| wa | -1.67135 | 0.62830 | [-2.34935, -1.01391] |
| omega_m | 0.34890 | 0.02096 | [0.32706, 0.37069] |

## The gap, measured

| param | Hessian sigma | posterior sigma | DESI published | posterior/published | widening |
|---|---|---|---|---|---|
| w | 0.085 | 0.212 | 0.22 | 0.97 | x2.49 |
| wa | 0.309 | 0.628 | 0.64 | 0.98 | x2.03 |

Reading: *widening* is how much the posterior is wider than the local Hessian ellipse. If widening alone explains the gap, the Stage 2 errors were the wrong object (a quadratic approximation of a curved posterior) and the posterior numbers are the ones to quote. Any residual factor is model content — fixed ns/As/tau, a compressed (lensing-marginalised) CMB, no perturbation sector — and sampling cannot remove it; it can only be stated.

## Convergence

- samples: **18900**; minimum effective sample size: **2556**

- R-1 (H0) = 0.0003
- R-1 (ombh2) = 0.0009
- R-1 (omch2) = -0.0000
- R-1 (w) = 0.0003
- R-1 (wa) = 0.0003

![posterior](figures/mcmc_w0wa_vs_desi.png)

## Checks

| # | check | status | numbers |
|---|---|---|---|
| M1 | chain convergence R-1 < 0.05 for w | **PASS** | R-1=0.0003 |
| M2 | chain convergence R-1 < 0.05 for wa | **PASS** | R-1=0.0003 |
| M3 | effective sample size > 500 (all params) | **PASS** | min ESS=2556 |
| M4 | posterior sigma(w) within a factor 2 of DESI's published | **PASS** | ours 0.212 vs 0.22 (ratio 0.97); Hessian was 0.085 (ratio 0.39) |
| M5 | posterior sigma(wa) within a factor 2 of DESI's published | **PASS** | ours 0.628 vs 0.64 (ratio 0.98); Hessian was 0.309 (ratio 0.48) |
| M6 | posterior mean w within 1.5 sigma of DESI Eq.24 | **PASS** | -0.4448 vs -0.4300+-0.2200 (-0.07 sigma) |
| M7 | posterior mean wa within 1.5 sigma of DESI Eq.24 | **PASS** | -1.6713 vs -1.7200+-0.6400 (+0.08 sigma) |

**Self-checks:** 7, **failures:** 0.