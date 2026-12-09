# Cost & Complexity Estimate — Push-Button Viability Assessor for Entropic/Holographic Dark Energy

**Status:** planning document only. No code written, no tool built.
**Date:** 2026-12-08 · **Author:** msi (cron)
**Question addressed:** what would it cost to build a tool that takes a proposed entropic/holographic dark-energy model and returns a defensible verdict on whether it is viable?

**Conventions used below.** `[S]` = sourced (see Source Ledger). `[E]` = my estimate, with its basis stated. No benchmark compute figure in this document is measured — all are ranges with a stated measurement method.

---

## 0. The originating video

Transcript retrievable. *"Did A 14-Year-Old Just Solve The Biggest Mystery In Physics?"* covers Liam Desré (14, Kingston, Ontario), who won a €5,000 second prize at EUCYS 2026 in Kiel for *"ΛCDM+S: Evaluating a Thermodynamic Extension to Standard Cosmology"* [S]. The video's own verdict is **no, he did not solve it — but the work is of professional-paper standard**. It walks through the 1998 SNe discovery and the 2011 Nobel [S], the ~5/27/68% composition, the 10^120 vacuum-energy failure, the coincidence problem, then the horizon toolkit: particle horizon (~46 Glyr), Hubble radius (~14 Glyr), event horizon (~16 Glyr); Bekenstein–Hawking S = A/4; the Cohen–Kaplan–Nelson bound; Li's 2004 event-horizon model; Easson–Frampton–Smoot's 2010 entropic force. Desré's "+S" term is a thermodynamic contribution that grows with time and is negligible early — the video's key criticism is that this design choice makes early-universe behaviour safe but late-time behaviour nearly degenerate with Λ. That criticism is the single most important input to this estimate.

---

## 1. What a real viability test scientifically requires

A credible test is a **parameter-inference problem, not a curve-fit**. It needs:

- **SNe Ia Hubble diagram** — distance modulus μ(z) with the full systematic covariance, not just statistical errors. Pantheon+ / DES-SN5YR class samples.
- **BAO** — DESI DR2 (14+ million galaxies and quasars) [S] as D_M/r_d, D_H/r_d, and the angle-averaged D_V/r_d.
- **CMB** — either compressed shift parameters (R, ℓ_A, ω_b, ω_c) or the full Planck TT,TE,EE+lowE likelihood. Compressed is 10× cheaper and adequate for a screening verdict.
- **H(z)** — cosmic chronometers (~30–40 points [E], from the Moresco-type compilations; verify count at ingest).
- **Growth rate fσ8** — RSD measurements, essential because a model that only fixes the *background* can still fail growth.

**Sampling.** Posteriors via MCMC; *evidence* (the Bayes factor) via nested sampling. MCMC alone cannot give you a Bayes factor without thermodynamic integration, which is fragile and should not be attempted here. A converged MCMC run needs R−1 < 0.01 and ESS > 1000 per parameter [E, standard diagnostic thresholds].

**"Usual range of probabilities and most likely value"** concretely means, in the report: 1-D marginalized posteriors as median with 68% credible interval; 2-D contours at 68% and 95%; the maximum a posteriori point; **Δln Z versus ΛCDM** on the Jeffreys scale; **χ²/dof**; and **ΔAIC = Δχ² + 2Δk**, **ΔBIC = Δχ² + Δk·ln N**. These are the numbers a referee would ask for. Nothing vaguer than this is a verdict.

---

## 2. What is already solved — the tool is glue, not physics

| Need | Already solved by | Status |
|---|---|---|
| Background + linear perturbations | **CLASS**, **CAMB** | Solved |
| Arbitrary/tabulated w(a) | **CAMB** supports tabulated w(a) by spline (`use_tabulated_w`) [S]; CLASS supports parametric w(a) and custom fluid modules [S] | Solved |
| Modified H(z) / extra fluid | CLASS "exotic energy"/fluid module; CAMB `DarkEnergyModel` base class [S] | Solved with a small patch |
| Likelihood library (SNe, BAO, CMB, RSD) | **Cobaya** (and CosmoSIS) — published likelihoods, covariances maintained | Solved |
| MCMC | **Cobaya**, **MontePython**, **CosmoMC**, **emcee** | Solved |
| Nested sampling / evidence | **dynesty**, MultiNest, PolyChord — all Cobaya samplers | Solved |
| Plots | `getdist` — corner plots, contour tables, LaTeX tables | Solved |

**Plainly:** ~80% of the tool already exists [E, from the table above]. The only genuinely new code is (a) a `Theory` class that maps the entropic model's parameters to a background H(z) and (b) the verdict logic. **No novel physics code is required for the background.** The perturbation sector is where novelty would be forced on you — see §5.

---

## 3. The model family specifically

**Inputs a candidate model must declare:**

1. **Entropy–area coefficient** — the `c` in ρ_DE = 3c²M_p²L⁻² [S, Li].
2. **Horizon definition** — Hubble radius R_H = c/H, future event horizon R_h, particle horizon, or apparent horizon. *This is not cosmetic.* Li shows the Hubble scale gives w = 0 (no acceleration) and the particle horizon gives w = −1/3 + 2/(3c) > −1/3 (also no acceleration); only the **future event horizon** yields w = −1/3 − 2/(3c) [S, Li]. Easson–Frampton–Smoot instead use the **apparent horizon** with T = ℏH/2πk_B and S ≈ 2.6×10^122 k_B [S].
3. **Entropy law** — Bekenstein–Hawking S = A/4, or a deformed (Tsallis/Barrow) form.
4. **Whether it reduces to ΛCDM at late times** — Li: c = 1 gives exactly w = −1 [S].

**Known weak points an automated test must expose:**

- **Λ-degeneracy by construction.** c = 1 *is* ΛCDM [S]. Any family containing ΛCDM as a member is a nested model; the Bayes factor will penalise it for the extra parameter unless the data actively pull c away from 1. This is the structural reason a "ΛCDM+S" variant can look successful while being untestable.
- **Horizon-choice sensitivity.** Same coefficient, different horizon → qualitatively different fate (no acceleration vs. acceleration) [S, Li]. A tool that hard-codes one horizon is answering a different question than the author's.
- **Perturbation ambiguity.** These models are specified at the level of the Friedmann equation. The growth of structure is then *not* uniquely predicted — different covariant completions give different fσ8. This is the deepest problem and is the reason RSD data is mandatory rather than optional [E, physics reasoning].
- **Discriminating data:** BAO+SNe in 0.5 < z < 2 (where w(z) differs most) and fσ8. CMB shift parameters mostly pin Ω_m h² and curvature, and are weak discriminators here [E].

---

## 4. Cost and complexity

**Engineering effort** [E, based on the component list in §2 and typical integration work]:

| Component | Days |
|---|---|
| Data ingest + covariance handling (SNe/BAO/CMB/H(z)/fσ8) | 2–3 |
| Model interface: `Theory` class → H(z), incl. event-horizon ODE | 4–8 |
| Sampler wrapper (Cobaya plugin, MCMC + dynesty) | 3–5 |
| Plotting / report (getdist + verdict table) | 2–3 |
| **Validation against published w0waCDM chains** | 3–5 |
| **Total** | **14–24 days** (≈3–5 weeks) |

Validation is the item most often omitted and it is not optional: if your harness cannot reproduce a published DESI w0waCDM contour, its verdict on a new model is meaningless.

**Compute.** A single CLASS/CAMB evaluation to ℓ_max ≈ 2500 is ~0.2–1 s [E — measure with `time` on 10 calls; the figure is dominated by the Boltzmann solver, not the likelihood]. A converged 6–8 parameter MCMC needs ~3×10^5 likelihood evaluations [E, from chain length × acceptance], i.e. **~17–85 CPU-hours**. An event-horizon model adds an integral to a = ∞ at each step and typically costs 2–5× more [E]. Nested sampling for evidence is 2–4× again. Memory: ~100–300 MB per process, 2–3 GB across 8 chains [E].

**On an 8-core workstation:** a single push-button assessment = **2–6 h wall**; with evidence = **6–20 h**. That is overnight, not interactive.

**Risk list (what blows it up):** undefined perturbation sector (could force original derivation — unbounded); event-horizon ODE stiffness and iterative solving; likelihood version drift; sampler convergence failures on multimodal c-posteriors; scope creep from "assess this model" to "derive this model's cosmology".

---

## 5. Where an automated verdict can be wrong

- **Prior dependence.** The posterior on c is prior-dominated when the data are uninformative; report the prior explicitly or the interval is fiction.
- **Evidence noise.** Nested-sampling Δln Z carries ~±0.1–0.3 scatter [E, typical for 6–8 params]. Any Bayes-factor claim below Δln Z ≈ 0.5 is not a result.
- **Fitting by construction.** c = 1 → ΛCDM [S]. χ²/dof will sit near 1 for essentially any model with a free amplitude; it is a sanity check, never evidence.
- **Cherry-picked datasets.** The DESI evolving-DE significance swings from **2.8σ to 4.2σ purely by swapping the SNe sample** [S]. A tool that lets the user pick one combination can manufacture either conclusion.
- **Overstated significance.** 3σ is not a detection [S: DESI's own framing].

**The tool must refuse to conclude:** that dark energy is disproven; a single scalar "viability score"; any verdict from one dataset combination; any Bayes factor without a stated prior and convergence diagnostics; and any growth/CMB prediction when the model's perturbation sector is unspecified.

---

## 6. Recommendation

**Do not build the general tool. Build the narrow slice: a null-test / distinguishability harness.** 3–5 days [E].

The narrow slice: ingest SNe + BAO + compressed CMB; take the candidate's H(z) as a **tabulated input** (no new physics code, no perturbation theory); fit {Ω_m, H_0, and the model's c or w-parameters}; then report Δχ², ΔAIC, ΔBIC, and — critically — **whether c is distinguishable from the ΛCDM value at all**.

That slice answers Mike's actual question, because for this model family the honest answer is almost always *"indistinguishable from ΛCDM within current data, and here is the number that says so."* Building the full MCMC+nested-sampling machine buys precision the data cannot support.

---

## Source Ledger

- EUCYS 2026 winners incl. *ΛCDM+S* (Liam Desre, 14, Canada, Physics 05) — uni-kiel.de/en/eucys2026/projects/eucys-2026-winners; prize tiers and €5,000 second prize — youthscience.ca/tc-eucys-2026-awards-announcement.
- 1998 SNe discovery / 2011 Nobel / composition / 10^120 problem — AIP "2011 Nobel Prize in Physics: The Accelerating Universe"; restated in the video and in Easson et al. §I.
- Cohen–Kaplan–Nelson bound, ρ_Λ = 3c²M_p²L⁻² — arXiv:hep-th/9803132.
- Li, event horizon, w = −1/3 − 2/(3c), c=1 → ΛCDM, Hubble/particle-horizon failures — arXiv:hep-th/0403127.
- Easson–Frampton–Smoot, apparent horizon, T = ℏH/2πk_B, S ≈ 2.6×10^122 k_B — arXiv:1002.4278.
- Horizon definitions, Hubble sphere is not a horizon, superluminal recession — Davis thesis, arXiv:astro-ph/0402278.
- Cosmological vs black-hole horizon entropy, GSL — arXiv:astro-ph/0305121.
- DESI DR2 14M tracers, 2.8–4.2σ SNe-dependence, revisions to ~3σ — web.ub.edu DESI release (page 404 at time of writing; figures cross-checked against Orbital Record's Oct-2026 summary).
- CAMB tabulated w(a) — camb.readthedocs.io/en/latest/dark_energy.html.
