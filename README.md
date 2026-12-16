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
candidate model is produced yet.

**Growth sector added (2026-12-14).** The harness could not previously see the
C6b part of the perturbation sector at all, which is why C6b is UNMENTIONED and the verdict is forced to
`no_verdict_criterion_unmentioned`. `cosmoviability/rsd.py` now wires the 63-point
f*sigma8 RSD compilation of Kazantzidis & Perivolaropoulos 2018 (arXiv:1803.01337v4,
Table II — machine-extracted from the PDF, not retyped), computed by CAMB on the *same*
run as the background. It reproduces the published fit: Omega_m = 0.274, sigma8 = 0.779
against their 0.28 / 0.78, and the published collapse of the Planck15 tension with
publication year (ours 6.06 -> 1.69 sigma for the 20 most recent points; theirs
4.97 -> 0.94). A **second, modern dataset** was added 2026-12-15 —
DESI DR1 full-shape f·σ8, 6 bins from arXiv:2411.12021v5 Appendix A (parsed from the PDF):
Ω_m = 0.309, σ8 = 0.829 against DESI's published 0.296 / 0.841. **C6 is split (2026-12-15)**: C6a (linear growth amplitude, this
result) is SOLVED, C6b (lensing, spectra, scale dependence) stays UNMENTIONED — the
verdict is unchanged. The split is in `refusals.py`, `docs/CRITERIA.md` and
`tests/test_refusals.py`.

`ROADMAP.md` = staged plan and spend;
`docs/VERIFICATION.md` = the L0-L5 ladder; `docs/CRITERIA.md` = pre-registered C1-C9.

**Wrapper for non-CAMB-native models (2026-12-16).** `cosmoviability/cobaya_theory.py`
adds `TabulatedW`, a subclass of Cobaya's own `camb` theory whose only override hands
CAMB the model's w(a) table (`set_dark_energy(use_tabulated_w=True, …)` — the same call
the rung-0 bridge makes). Products, parameter translation and derived `rdrag` are
inherited, so a model run and a ΛCDM control differ in w(a) and nothing else.
`scripts/verify_tabulated_theory.py`: 17 checks — w(a)≡−1 through the wrapper reproduces
native CAMB exactly (D_A 0.0e+00, H 0.0e+00, rdrag rel 8.3e-15, SNe χ² 1403.754300 and
BAO χ² 28.906710 unchanged), wrapper(HolographicDE) == `theory.from_model` to 1.3e-10 in
D_A, c moves the BAO χ² by 553.6 (c=3 vs 2), c=0.8 (w(0)=−1.023) evaluates through
`ppf` at χ² 35.159, and the model's Ω_m is CAMB's (w(0) −0.609196 vs the Ω_m=0.20 default
−0.631459). Traps recorded: `get_can_support_params()` must list the knobs;
`params_values_dict` carries only H0/mnu/ombh2/omch2/tau so a knob comes from
`self.provider.get_param(...)`; Cobaya components take one positional info dict.
First model this puts in front of the data: **HolographicDE (c)** — see `ROADMAP.md` Stage
5d. First fit, `scripts/run_model_fit.py` → `reports/holographic_de.{md,json}`, same fitting
protocol as the controls (it imports `run_fit.fit` and swaps only the builder): Pantheon+
(M marginalised) + DESI DR2 BAO gives **c = 0.989 ± 0.077**, H0 = 63.69 ± 1.13, omch2 =
0.0874 ± 0.0064, χ² = 1412.715 (dof 1600), Δχ² = +3.461, ΔAIC +1.46, ΔBIC −3.92 against
ΛCDM; BAO alone gives c = 0.932 ± 0.149 with H0 flagged FLAT. No verdict from it — C6b is
still unmentioned and the errors are inverse-Hessian, not credible intervals. The first run
of that fit was wrong in a way worth knowing: Cobaya's state cache is keyed on the params a
component is *assigned*, and `c` arrives through `provider.get_param`, so χ² came back
identical at c = 0.5, 1, 2, 3; verify check W3b now pins the fix.

## Verifying it

```bash
.venv/Scripts/python.exe -m pytest -q          # 96 offline unit tests
.venv/Scripts/python.exe scripts/run_fit.py    # Stage 1b control fits, ~70 s, 26 self-checks
.venv/Scripts/python.exe scripts/verify_tabulated_theory.py  # Cobaya wrapper for non-CAMB models, 19 checks
.venv/Scripts/python.exe scripts/run_model_fit.py  # HolographicDE(c) fit -> reports/holographic_de.md, ~30 s
.venv/Scripts/python.exe scripts/verify_growth.py   # growth sector rung 0, 6 checks
.venv/Scripts/python.exe scripts/run_growth_fit.py  # f*sigma8 fit + report, ~2.5 min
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
cosmoviability/cobaya_theory.py  Cobaya Theory wrapper: puts a non-CAMB-native model
                              (HolographicDE, TabulatedH) in front of the real likelihoods
scripts/run_model_fit.py      HolographicDE(c) fit through that wrapper -> reports/holographic_de.{md,json}
scripts/triage_queue.py       apply data/queue-triage.json: refuse papers, keep real model specs
scripts/verify_tabulated_theory.py  W1-W7 wrapper checks (identity, same path, cache, crossing, refusal)
cosmoviability/fitkit.py      chi2, analytic M marginalisation, Delta-chi2/AIC/BIC
                              (likelihoods themselves come from Cobaya, not this package)
cosmoviability/rsd.py         f*sigma8 likelihood: analytic sigma8 marginalisation,
                              publication-year split, tension metric, growth shape
scripts/extract_desi_rsd_table.py  DESI DR1 f*sigma8 (arXiv:2411.12021v5 App.A) PDF -> CSV
data/rsd/kp2018_fsigma8.csv   63-point RSD compilation, machine-extracted from the PDF
scripts/run_fit.py            control fits + 26 self-checks -> reports/control_fits.{md,json}
scripts/extract_rsd_table.py  PDF -> CSV (count, index continuity, spot values asserted)
scripts/verify_growth.py      growth rung 0: CAMB vs independent ODE, ordering trap, dataset
scripts/run_growth_fit.py     f*sigma8 fit -> reports/growth.{md,json}
scripts/verify_theory.py      L0: bridge reproduces CAMB's own Lambda-CDM
scripts/check_likelihood_plumbing.py  L2: our chi2 vs Cobaya's on real data
tests/                        offline unit tests (test_models, test_fitkit, test_refusals, ...)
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

## The evaluation space — a queue of papers, navigable in many dimensions

Beyond the fixed control fits, the harness now keeps a **navigable space**: a queue
of public papers, every fitness measure recorded as a typed and *addressed*
measurement, and a projection layer that lets you look at the space two or three
dimensions at a time **with an account of what each view loses**.

Read [`docs/SPACE.md`](docs/SPACE.md) for the design argument. The short version:

- **A model has no bare `w0`** — it has `w0` *given a dataset combination*, because
  C5 forbids a verdict resting on one combination. So the space's unit is the
  configuration (model × combination), not the model.
- **High dimensionality is forced, not chosen.** This repo already refuses a
  `viability_score`; if a candidate cannot be collapsed to one number, every 2-D
  picture is a lossy projection, so the projection ships with its losses.
- **Dimension selection is audited, not asserted.** Pairs are scored on coverage,
  redundancy (|r|), Fisher discrimination and salience — reported separately, never
  collapsed. Every view reports `1 − R²` for every other dimension, and
  `rank_stability` reports each entity's rank *range* across the top-k views instead
  of a rank.
- **Absence is a value.** A dimension that exists but was not measured is stored as
  `refused` / `not_computed` / `not_applicable` **with a reason**.
- **Papers are fetched, never recalled.** Every arXiv ID must match an `expect`
  substring in the title returned by the live API, or it is refused. Two IDs recalled
  from memory were wrong while building this and neither reached the store.

```bash
python scripts/refresh_queue.py            # verify seeds against the live arXiv API
python scripts/ingest_fitness.py           # reports/*.json -> typed measurements
python scripts/project_space.py            # write the space artifacts
python scripts/build_space_site.py         # write the navigator
python scripts/navigate_space.py check     # consistency checks, exit 1 on failure
```

Open **`reports/space/index.html`** in any browser — no server, no CDN. Switch axes,
see the coverage/status mix and the information-loss panel for that view. The
navigator recomputes the projection statistics in JavaScript and compares them with
the Python that generated the file; the `match` badge is two independent
implementations agreeing to ~1e-9.

**Current state, stated plainly:** 139 dimensions measured over 13 configurations
from **2 evaluated models**, and 17 queued candidates (15 deferred — no
implementation). Both spaces correctly report `sufficient: false`, because two
independent models cannot support a pair ranking, a PCA or a rank stability. The
machinery is therefore demonstrated on `cosmoviability/synthetic.py`, a clearly
labelled 40-candidate population with planted structure that is never mixed with real
measurements — select "synthetic calibration population" in the navigator to see it
working. The queue is the bottleneck, not the navigation.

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
