# The evaluation space

How a queue of public papers becomes a navigable high-dimensional space of fitness
measures, and how a 2-D or 3-D view of that space is chosen — and audited.

This document is the design argument. The executable form is
`cosmoviability/measures.py`, `cosmoviability/queue.py`, `cosmoviability/space.py`;
the navigator is `reports/space/index.html`; the current state is
`reports/space/projection.md`.

---

## 1. Why this space is high-dimensional, and cannot be made low-dimensional

`cosmoviability/refusals.py` already refuses a `viability_score`:

> *"no single scalar; the deliverable is a set of measured statements"*

That refusal is the reason this document exists. If a candidate model cannot be
collapsed to one number, then:

* the space genuinely is high-dimensional, and
* **every 2-D picture of it is a lossy projection**, which must therefore be
  shipped with an account of what it loses.

The dimensionality is not a modelling preference to be tuned. It is a consequence
of a prior commitment about honesty, and the projection machinery below is what
that commitment costs.

A second consequence: a ranking is a 1-D projection with the loss hidden. So this
system produces **rank stability** (a range per entity across defensible views)
rather than a league table.

---

## 2. What a point is

Three distinct things get confused in this kind of system, and keeping them apart
is most of the design:

| object | is | example |
|---|---|---|
| **paper** | a source | `DESI DR2 Results II`, arXiv:2503.14738 |
| **candidate** | a model specification | `w0waCDM`, 4 free parameters |
| **configuration** | *a measurement* of a candidate | `w0waCDM` fitted to `bao_cmb_eu` |
| **measurement** | one number, or its recorded absence | `w0 = −0.4362` on that configuration |

A paper is **not** a model. A data release, a prior derivation, a method paper and
an anchor analysis are inputs to the harness; only a paper that *proposes a model*
spawns a candidate. Conflating them fills an "evaluation queue" with things that
were never candidates.

**A model has no bare `w0`.** It has `w0` *given a dataset combination*.
`C5` forbids a verdict resting on one combination, so the combination is part of the
measurement's address, not a footnote. The space therefore has two levels, and axes
from different levels are never paired:

* **configuration space** — point = (candidate, combination). The statistically
  populated space.
* **candidate space** — point = candidate. Only aggregate quantities: the declared
  composite axes and the criteria profile.

### Pseudo-replication

Twelve configurations from two models are **two** independent models measured six
ways. Statistics that treat the twelve as twelve samples report confidence the data
do not contain. `Space._independence()` counts both and the report states which is
which, because this is the single easiest way for a navigation tool to lie.

---

## 3. What the dimensions are

`cosmoviability/measures.py` registers **29 measures in 7 families** (fit, evidence,
tension, outcome, diagnostic, cost, metadata) with three enforced properties:

1. **Direction is declared, and `neutral` is a real answer.** `w0` is not "better"
   when it is further from −1 — that is the entire subject of the study. Every
   outcome *value* is `neutral`; only a `sigma_*` (a precision) may carry a merit
   direction. A validator enforces this, because a mislabelled direction silently
   turns a projection into a leaderboard.
2. **Non-measurement is a value.** A dimension that exists but was not measured is
   stored as `refused` / `not_computed` / `unavailable` / `not_applicable` **with a
   reason**, never as a missing row and never as 0. `refusals.py` treats an
   unmentioned criterion as a finding; a silently missing measurement would be the
   same dishonesty in a different costume.
3. **Declared axes are population-independent.** A composite like
   `evidence_vs_lcdm = −max(ΔAIC)` depends only on the candidate's own
   measurements. A coordinate that shifts when an unrelated paper joins the queue is
   not a coordinate.

The six declared composite axes (formulas in the registry):

| axis | formula | reads |
|---|---|---|
| `evidence_vs_lcdm` | `−max(ΔAIC)` over combinations | favoured vs ΛCDM on the *weakest* combination |
| `parsimony_penalty` | `−n_free_params` | plain complexity, visible rather than folded away |
| `departure_from_lcdm` | `max(|w0+1|/σ(w0))` | strength of departure; **not** merit |
| `w0_spread_across_combos` | `max(w0) − min(w0)` | does the answer move when the data change (C5) |
| `agreement_with_published_precision` | `1 − mean|log(σ_ours/σ_pub)|` | does this pipeline extract the same information |
| `constraining_power` | `min(prior width / posterior width)` | are data or prior setting the constraint (C7) |

`evidence_vs_lcdm` uses the **worst** combination rather than the best: that is C5
applied to a coordinate. A preference that exists on one sample only is not allowed
to become an axis.

---

## 4. Dimension selection — the actual question

Given *d* ≈ 139 measured dimensions and *n* points, which two (or three) do you
show? There is no neutral answer, so the system refuses to have one. Instead:

### 4.1 Three layers, in order of authority

1. **Declared axes** — population-independent, hand-written formulas,
   physics-readable labels. Primary.
2. **Raw measured dimensions** — every `(measure, combination)` that exists. The
   full space; mixed units, sparse.
3. **Data-driven axes (PCA)** — fitted to the current population, and flagged
   *population-relative*: add a point and the axes move, so a PCA coordinate is not
   a coordinate. Useful for seeing structure, useless for bookmarks.

### 4.2 Every pair is scored on four separate things

Presented as separate numbers with separate meanings, never collapsed:

* **coverage** — fraction of the applicable entities present on both axes;
* **|r|** — linear redundancy. A pair at |r| ≈ 1 is a 1-D blob wearing a 2-D frame;
* **discrimination** — Fisher ratio of between-class to within-class scatter, or
  `null` **with the reason** when the class set cannot support it (singleton
  classes, < 2 classes, zero within-class scatter);
* **salience** — geometric mean of the two coefficients of variation, dimensionless
  so mixed units compare.

`score = discrimination × (1−|r|) × coverage`, falling back to
`salience × (1−|r|) × coverage` when discrimination is undefined; `score_basis`
names which. Any component can be re-sorted on, and the reader is invited to.

**Excluded from being axes at all:** dimensions with no variation. A "2-D view"
whose axis is constant is a 1-D plot in a 2-D frame, and it *won the first demo run*
because zero within-class scatter inflates the Fisher ratio. The gate is now
explicit (`coverage()["constant"]`).

### 4.3 Every view ships with its losses

For a chosen pair, each other dimension is regressed on the two axes over complete
cases; `residual = 1 − R²` is the fraction of that dimension's variation the view
does not carry. The report lists the five worst-preserved dimensions by name.

Two honesty notes travel with the number, in the output itself:

* it measures **linear** recoverability only — a dimension that is a curved
  function of the pair scores as lost even when a human can see it;
* it uses complete cases, whose count is printed, because imputing missing cells
  would manufacture structure.

### 4.4 The answer is a range, not a rank

`rank_stability()` takes the top-*k* pairs by the composite score, ranks entities
inside each, and reports each entity's **best and worst rank** plus the mean
Spearman agreement between views. An entity whose rank moves 1 → 7 between
defensible views has no position in this space yet, and the range is the finding.

This is the operational meaning of "selecting dimensions": you do not pick one
projection and assert it; you characterise the *space of views* and report what
survives across it.

### 4.5 What the standard toolkit offers, and why the pieces here are the pieces here

Reading, for the general problem:

* **PCA** — Jolliffe, *Principal Component Analysis* (Springer; 2nd ed. 2002). The
  canonical reference for what PCA does and does not preserve.
* **Fisher's linear discriminant** — Fisher (1936), *The use of multiple
  measurements in taxonomic problems*. The between/within scatter ratio used as
  `discrimination` is his criterion.
* **Projection pursuit** — Friedman & Tukey (1974), *A projection pursuit algorithm
  for exploratory data analysis*, IEEE Trans. Comput. 23, 881. The origin of
  "choose the projection that maximises an interestingness index", which is exactly
  the pair-ranking idea above with a different index.
* **The grand tour** — Asimov (1985), *The grand tour: a tool for viewing
  multidimensional data*; and Cook & Swayne, *Interactive and Dynamic Graphics for
  Data Analysis* (Springer, 2007). The literature's answer to "which 2-D view" is
  often **none of them — animate through many**. Worth knowing before trusting any
  single frame; a tour is the natural next step for this viewer if `n` grows.
* **UMAP / t-SNE** — `umap-learn` (BSD-3) and the t-SNE literature. Deliberately
  *not* adopted here: both need many more samples than a candidate queue will ever
  hold, both distort global distances (the thing we are trying to measure), and
  neither is deterministic in a way that suits a reproducibility claim. Recorded
  as a considered-and-declined option in §6.

The distinctive part of this document is not any of those methods. It is the
**loss accounting attached to every view** and the **refusal to output a rank
without its range** — which is what this project's existing refusal layer forces.

---

## 5. The queue

`data/queue-seeds.json` declares seed papers; `scripts/refresh_queue.py` fetches
them from the live arXiv API and stores exactly what came back, with `fetched_utc`.

**Two gates, both earned during the build:**

* **Verification gate.** Every seed carries an `expect` substring that must appear
  in the returned title or the paper is refused and the mismatch printed. This
  exists because two IDs recalled from memory were wrong:
  * `2411.06000` believed to be the CMB-compression paper behind DESI's prior →
    actually *Cosmology From CMB Lensing and Delensed EE Power Spectra Using
    2019-2020 SPT-3G*;
  * `gr-qc/0101002` believed to be Chevallier–Polarski 2001 → actually *Toward
    Quantum Gravity II*.

  Neither was ever written to the store. The CPL parametrisation is therefore cited
  **by name with no arXiv ID**, because an unverified ID is worse than a missing one.
* **Role gate.** A paper already stored in a deliberate role is not reclassified by
  a keyword search that happens to match it. Measured bug: DESI DR2 II was stored
  as `anchor`, a discovery query overwrote it to `candidate_source`, and it
  reappeared as a candidate model classified `neutrino`.

Discovery results are not pinned: a later run may find newer papers, which is the
point of a queue. The store records what the API returned and when.

Discovered candidates get a family from a declared keyword rule, and the note says
so in capitals — **family is a heuristic, not a reading**, and must be reviewed
before being used to stratify anything.

---

## 6. Reuse survey (fleet doctrine, recorded where the decision lives)

| capability | what exists | verdict |
|---|---|---|
| arXiv metadata | `arxiv` 4.1.1, MIT, released 2026-12-09 | **adopted** |
| measurement store | SQLite (stdlib) | **adopted** |
| experiment tracking | MLflow 3.18.1, Apache-2.0 | **declined.** Its data model is "numeric metric that rises over time"; half of what must be stored is not a number (`refused`, `not_applicable`, `UNMENTIONED` *with a reason*). Flattening that into a float column is precisely how the refusal layer dies — an absent measurement and a zero measurement become the same thing. Adopting it would cost more than the ~400 lines it replaces. |
| linear algebra / PCA | NumPy `linalg.svd`; `scikit-learn` 1.10 BSD-3 | **NumPy adopted; sklearn declined for now.** PCA *is* the SVD of a centred, scaled matrix; NumPy is the canonical implementation, not a reimplementation. sklearn becomes worth its weight when more estimators are needed. |
| nonlinear embedding | `umap-learn` 0.6.0, BSD-3 | **deferred.** Needs ≫ *n* samples than the queue will hold; distorts global distances; non-deterministic for our purposes. Revisit only if the queue reaches the hundreds. |
| persistent job queue | `backlite`/`liteq` (Go), `huey` (MIT, SQLite backend) | **declined.** These run background *tasks*; this queue holds *things awaiting a verdict*, including ones that will never be computable. A task runner has no state for "deferred, because no implementation exists" with the reason attached. SQLite state machine, ~60 lines. |
| plotting | matplotlib (already present) for static figures | **adopted** for figures; the navigator is hand-written SVG with no CDN so the file is standalone and offline. |

The pattern in three of five declines is the same: the library's ontology cannot
represent `not measured, and here is why`, which is the load-bearing idea.

---

## 7. Navigating it

**From outside** (no server, no build): open `reports/space/index.html`. Every
dimension is an axis choice; each view reports its coverage, status mix and
information-loss table. Views are deep-linkable:
`?ds=1&level=candidate&ax=…&ay=…`.

The navigator recomputes Pearson *r*, the Fisher ratio and the information-loss
regression **in the browser** and compares them against the Python that generated
the file. A green `match` badge means two independent implementations agree to ~1e-9;
a red `MISMATCH` means the viewer is lying and must not be used. (The first version
of this check was red for a false reason — Python's report rounds to 4 dp and the
tolerance was 1e-6 — so the self-check now carries unrounded values.)

**From inside** (shell or agent):

```bash
python scripts/navigate_space.py queue                 # queue state
python scripts/navigate_space.py papers                # verified paper queue
python scripts/navigate_space.py dims  --level candidate
python scripts/navigate_space.py top   --level candidate -k 6
python scripts/navigate_space.py loss <A> <B> --level candidate
python scripts/navigate_space.py points <A> <B>
python scripts/navigate_space.py show  w0wa_cpl@bao_cmb_eu
python scripts/navigate_space.py check                 # consistency, exit 1 on failure
```

**From JSON**: `reports/space/space.json` holds the registry, the papers, the queue,
every measurement with its status and reason, the criteria profiles and the
refusals. Any external tool can read it without importing this codebase.

---

## 8. Current state, stated plainly

* **139 dimensions** measured across **13 configurations** (2 control models × 6
  combinations, plus one MCMC re-inference of `bao_cmb_eu`).
* **17 candidates** in the queue: 2 evaluated, 15 `deferred` with the reason "no
  model implementation in this pipeline".
* **Both spaces report `sufficient: false`.** Two independent models cannot support
  a pair ranking, a PCA or a rank stability. The queue is the bottleneck, not the
  navigation, and the report says exactly that rather than plotting two dots and
  calling it a map.
* Therefore the dimension-selection machinery is demonstrated on
  `cosmoviability/synthetic.py` — a **clearly labelled, never-mixed** population of
  40 candidates in 4 families with planted structure (one planted-orthogonal
  dimension, one planted-unstable candidate, one planted-sparse dimension). The
  tests assert against those planted facts, which is the only way a test can fail
  for the right reason. Open the navigator's `synthetic calibration population`
  dataset to see it working.
* **The claim that matters today**: the instrument is built, calibrated and
  self-checking; the population is not yet large enough to point it at.

## 9. What would make this useful next

1. **Fill the queue with evaluated candidates**, not deferred ones. The navigation
   needs ≥ 3 independent models to say anything, and ≥ ~12 to say it with a straight
   face. That means implementing a few of the discovered model families' `H(z)` —
   each one is an afternoon, and each dilutes the "background-only" restriction that
   C6 already flags.
2. **A grand tour.** Given the loss numbers, animating through many projections is
   more honest than any single frame, and it is a well-trodden method (§4.5).
3. **Stage 4 nested sampling**, which would populate `delta_dic_vs_lcdm` and let the
   evidence family stop being a placeholder.
