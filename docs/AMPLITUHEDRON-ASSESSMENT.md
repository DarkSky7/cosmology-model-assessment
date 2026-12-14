# Assessment — amplituhedron / positive-geometry differential forms

**Question (Mike, 2026-12-14):** is it worth adding amplituhedron geometric
differential-form capabilities to this project?

**Verdict: no — not to this pipeline.** It has no contact with any quantity this
harness measures, there is no adoptable implementation, and the cost is months of
theory attention against a project whose stated bottleneck is "17 candidates, 15
deferred for lack of an `H(z)`" (one afternoon each). A separate, clearly-walled
research spike is defensible; a capability of `cosmoviability/` is not.

Recorded here so the decision is not re-litigated from memory.

---

## 1. Three different objects, commonly conflated

| object | what it is | what its canonical form computes |
|---|---|---|
| **amplituhedron** (Arkani-Hamed–Trnka 2013, arXiv:1312.2007) | positive geometry in the Grassmannian, flat-space | planar N=4 SYM scattering (integrands) |
| **cosmological polytope** (Arkani-Hamed–Benincasa–Postnikov 2017, arXiv:1709.02813) | polytope attached to a graph *G* | the contribution of that graph to the **wavefunction of the universe**, conformally coupled scalar toy model, tree level |
| **canonical form** (the technique) | unique top form with logarithmic singularities only on the boundaries | whichever observable the geometry is defined for |

The amplituhedron proper is an **S-matrix** object. ΛCDM is a **background +
perturbation** fit. There is no map between them. The only real bridge from this
technique into cosmology is the cosmological polytope, and it lands on the
**wavefunction of the universe** — i.e. tree-level primordial correlators in toy
scalar theories — not on `H(z)`, distances, or any likelihood.

## 2. Why there is no interface in this repo

Everything `cosmoviability/` measures is background-level: a model → tabulated
`w(a)` → CAMB → compressed/real likelihoods → posterior → criteria ledger. The
canonical form of a positive geometry produces a **symbolic wavefunction
coefficient**, which is not a measurement, has no dataset combination, and cannot
enter the evaluation space (`docs/SPACE.md` §2: a method paper is not a candidate;
a candidate is a model specification with an `H(z)`).

The one honest conceptual home is **C6 — the perturbation sector — which is
`UNMENTIONED` by design** and forces the verdict to
`no_verdict_criterion_unmentioned`. Positive geometry is a candidate way to *think*
about C6, not a way to *close* it: no cosmological-polytope result in the
literature yields an observable at the precision of the compressed CMB already
wired in.

## 3. Reuse survey (measured 2026-12-14, this box)

| capability | what exists | verdict |
|---|---|---|
| amplituhedron boundaries | `amplituhedronBoundaries` — **Mathematica package**, Lukowski et al., arXiv:2002.07146 | not adoptable here (no Wolfram runtime) |
| cosmological-polytope canonical forms | no library. The computable content is algebraic: toric ideal of every cosmological polytope has a squarefree Gröbner initial ideal → regular unimodular triangulation (Juhnke-Kubitzke–Solus–Venturello, arXiv:2303.05876) | requires a CAS |
| CAS on this box | `wolframscript`, `Singular`, `Macaulay2`, `sage`, `topcom`, `normaliz` — **all absent**; only `sympy 1.14.0` | from-scratch build |
| PyPI: `amplituhedron`, `positive-geometry`, `cosmological-polytopes` | **404 / 404 / 404** | nothing to import |

So the "capability" is a research codebase: symbolic canonical-form computation on
triangulations of polytopes, with no upstream to lean on, no test oracle except
published closed-form results, and no licence question that matters because there
is nothing to license.

## 4. Opportunity cost, stated in this project's own units

The evaluation space needs ≥3 independent models to say anything and ≥12 to say it
with a straight face (`docs/SPACE.md` §9). Each deferred candidate costs about an
afternoon. The effort this capability would absorb — weeks to months of attention,
zero datasets, zero verdicts — buys, at the project's actual exchange rate, the
**entire** population problem plus Stage 4 nested sampling. That trade is not close.

## 5. If it is pursued anyway — the only defensible shape

1. **Separate repo or branch. Never inside `cosmoviability/`.** This package's
   invariant is "every module produces measurements or refusals"; a symbolic
   wavefunction module has neither.
2. **Rung 0, falsifiable, before any new geometry.** Reproduce one *published*
   wavefunction coefficient from arXiv:1709.02813 for the smallest non-trivial
   graph, using `sympy` plus a triangulation computed explicitly — no new
   formalism. The paper's closed form is the oracle (`check_camb_agreement.py` is
   the pattern: a measured number or it did not happen).
3. **Kill criterion.** If the smallest graph does not reproduce within ~2–3 focused
   sessions, this is a research collaboration, not a capability, and it should stop.
4. **Graduation test.** It becomes worth maintaining only when it yields an
   **observable** — a bispectrum/non-Gaussianity template that CAMB cannot produce
   and a survey could constrain. Until then it is formalism, and formalism does not
   get a fitness measure.

## 6. The reframe worth more than the original question

If the underlying interest is "can this project say something about perturbations?"
then the high-value move is not positive geometry — it is wiring an **existing**
perturbation observable into the CAMB path this repo already owns (an `fσ8`/RSD
likelihood, or a real `planck_2018_highl_plik.TTTEEE_lite_native` / CamSpec leg,
both already installed). That is days, not months, reuses everything in place, and
is the only thing that moves C6 from `UNMENTIONED` to measurable — i.e. the only
route from `no_verdict_criterion_unmentioned` to a verdict that can be called.
