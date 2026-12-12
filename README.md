# cosmology-model-assessment

A push-button assessor for whether a proposed cosmological model is **viable** —
being built narrowest-first, as a null test against ΛCDM rather than a general
inference engine.

Target model family: entropic / holographic dark energy, where the entropy of a
cosmological horizon is invoked in place of a cosmological constant.

**Status: Stage 2 closed (2026-12-12)** — the published-contour gate is passed. Two
*published* CMB compressions are wired (`cosmoviability/cmb.py`): DESI DR2 Eq. A1/A2 on
(theta*, omega_b, omega_bc) and Chen-Huang-Wang 2019 on (R, l_A, omega_b). On DESI DR2
BAO + CMB we reproduce DESI's own Table V row: w0 = -0.4362 vs -0.43 +- 0.22,
wa = -1.6706 vs -1.72 +- 0.64, H0 = 63.64 vs 63.7, Om = 0.3502 vs 0.353 +- 0.022, with
Delta-chi2(LambdaCDM - w0wa) = 8.08 against their published 8.0; the two independent
compressions agree on w0/wa at 0.23/0.19 combined sigma. See `reports/stage2_cmb.md`
(11/11 checks). **Not closed:** our marginalised errors are ~half DESI's (Hessian ellipse
vs a curved posterior, and ns/As/tau fixed) — that gap is Stage 4. No verdict on any
candidate model is produced yet. `ROADMAP.md` = staged plan and spend;
`docs/VERIFICATION.md` = the L0-L5 ladder; `docs/CRITERIA.md` = pre-registered C1-C9.

## Verifying it

```bash
.venv/Scripts/python.exe -m pytest -q          # 20 offline unit tests
.venv/Scripts/python.exe scripts/run_fit.py    # Stage 1b control fits, ~70 s, 26 self-checks
.venv/Scripts/python.exe scripts/verify_cmb.py # CMB compression vs its published sources, 11 checks
.venv/Scripts/python.exe scripts/run_cmb_fits.py  # Stage 2 gate vs DESI Table V, ~140 s
python scripts/check_camb_agreement.py         # theory bridge vs CAMB's own ΛCDM
python scripts/check_likelihood_plumbing.py    # our χ² vs Cobaya's, 1657 SNe + 13 BAO
```

`pytest` is not a dependency of the package; install it into the venv with
`uv pip install pytest --python .venv/Scripts/python.exe`. Data lives in `DESI/` (122 MB,
git-ignored); `scripts/install_likelihood_data.py` fetches it.

## Why it is narrow on purpose

~80% of a full assessment already exists (CLASS/CAMB for the background, Cobaya for
likelihoods and sampling, getdist for plots). The only genuinely new code is the map from
a model's parameters to H(z), and the verdict logic. So the first deliverable is not a
framework — it is the smallest thing that can say *"this model is indistinguishable from
ΛCDM within current data, and here is the number that says so."*

## Layout

```
cosmoviability/models.py      LCDM | HolographicDE (Li 2004 event horizon) | TabulatedH
cosmoviability/theory.py      CAMB Theory hook: a model's w(a) -> use_tabulated_w
cosmoviability/fitkit.py      chi2, analytic M marginalisation, Delta-chi2/AIC/BIC
                              (likelihoods themselves come from Cobaya, not this package)
scripts/run_fit.py            control fits + 26 self-checks -> reports/control_fits.{md,json}
scripts/verify_theory.py      L0: bridge reproduces CAMB's own Lambda-CDM
scripts/check_likelihood_plumbing.py  L2: our chi2 vs Cobaya's on real data
tests/                        20 offline unit tests (test_models, test_fitkit)
docs/VERIFICATION.md          the L0-L5 verification ladder
docs/CRITERIA.md              pre-registered criteria C1-C9 + ledger schema
ROADMAP.md                    stages, effort, projected spend
COST-COMPLEXITY-ESTIMATE.md   the Stage-0 estimate and its source ledger
```

## Quickstart

```bash
.venv/Scripts/python.exe -m pytest -q        # offline, no data files, no network
.venv/Scripts/python.exe scripts/run_fit.py  # needs DESI/ data, ~70 s
python scripts/spend.py --days 3             # measured spend, at published rates
```

```python
from cosmoviability.models import LCDM, HolographicDE

lcdm = LCDM(Omega_m=0.315)
hde  = HolographicDE(Omega_m=0.315, c=1.0)

hde.w(0.0)        # -0.885, NOT -1: c=1 only reaches Λ as Omega_DE -> 1
hde.Omega_DE(1100)  # ~2e-4: dark energy is negligible in the early universe
hde.comoving_distance_Mpc(1.0)   # for BAO D_M comparisons
```

Bring your own model as a table — it will refuse to extrapolate:

```python
from cosmoviability.models import TabulatedH
mine = TabulatedH(z=[0.0, 0.5, 1.0], H=[67.4, 92.0, 118.0], name="my-model")
mine.H(1.5)   # ValueError: outside the tabulated range — refusing to extrapolate
```

## The two traps this code exists to avoid

1. **Forward-integrating the holographic ODE** silently returns a matter-only universe
   (~1e-5 dark energy today, for every c). Ω_DE must be fixed today and integrated
   backward.
2. **"c = 1 is exactly ΛCDM"** is false as usually stated: w = −1/3 − 2√Ω_DE/(3c) needs
   Ω_DE → 1. At the observed Ω_DE ≈ 0.685, c = 1 predicts w ≈ −0.885. Conversely
   c → ∞ gives w → −1/3, not −1.

## Rules of honesty (binding on every stage)

- χ²/dof ≈ 1 is never evidence — any free amplitude achieves it.
- No single scalar "viability score".
- No Bayes factor without a stated prior and convergence diagnostics.
- No verdict from a single dataset combination; the DESI evolving-DE significance alone
  moves 2.8σ→4.2σ by swapping the SNe sample.
- No growth/CMB prediction when the model's perturbation sector is unspecified.
- Indistinguishable ≠ confirmed. It means untested.

## Licence

MIT.
