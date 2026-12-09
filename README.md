# cosmology-model-assessment

A push-button assessor for whether a proposed cosmological model is **viable** —
being built narrowest-first, as a null test against ΛCDM rather than a general
inference engine.

Target model family: entropic / holographic dark energy, where the entropy of a
cosmological horizon is invoked in place of a cosmological constant.

**Status: Stage 1a** — the model layer exists and is tested; there is no likelihood
layer yet, so this cannot currently produce a verdict. See `ROADMAP.md` for the staged
plan, effort, and measured/projected spend; `COST-COMPLEXITY-ESTIMATE.md` for why the
plan is deliberately narrow.

## Why it is narrow on purpose

~80% of a full assessment already exists (CLASS/CAMB for the background, Cobaya for
likelihoods and sampling, getdist for plots). The only genuinely new code is the map from
a model's parameters to H(z), and the verdict logic. So the first deliverable is not a
framework — it is the smallest thing that can say *"this model is indistinguishable from
ΛCDM within current data, and here is the number that says so."*

## Layout

```
cosmoviability/models.py      LCDM | HolographicDE (Li 2004 event horizon) | TabulatedH
tests/test_models.py          14 offline tests pinning the physics limits
scripts/spend.py              what the work actually cost (DeepSeek token accounting)
ROADMAP.md                    stages, effort, projected spend
COST-COMPLEXITY-ESTIMATE.md   the Stage-0 estimate and its source ledger
```

## Quickstart

```bash
python tests/test_models.py        # offline, no data files, no network
python scripts/spend.py --days 3   # measured spend, at published rates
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
