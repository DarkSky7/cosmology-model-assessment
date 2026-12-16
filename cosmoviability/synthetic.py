"""A SYNTHETIC population with planted structure -- instrument calibration only.

Nothing here is physics and nothing here may be mixed with real measurements.  Its
single purpose is that the dimension-selection machinery in ``space.py`` can be
shown to *work*: with two real candidate models the space is too small to compute a
pair ranking, a PCA or a rank stability, and an untested instrument that reports
"not computable" is indistinguishable from a broken one.

The planted structure, so the tests can assert against known truth:

* **4 families** (`alpha`, `beta`, `gamma`, `delta`) with distinct centres in the
  (evidence, departure-from-LCDM) plane, so a discriminating pair EXISTS and the
  Fisher ranking must find it.
* **One dimension planted orthogonal** to that plane (`constraining_power` is drawn
  independently), so ``information_loss`` must name it as the worst-preserved
  dimension of the evidence-vs-departure view.  This is the assertion that proves
  the loss accounting is not decorative.
* **One deliberately unstable candidate** (a family-`delta` member pushed far along
  the orthogonal direction) so ``rank_stability`` must report a non-zero rank range.
* **One deliberately sparse dimension** (``delta_dic_vs_lcdm`` present on 3 of 40
  candidates) so the coverage gate must exclude it.

All values are generated from a fixed seed and are reproducible.
"""

from __future__ import annotations

import numpy as np

FAMILIES = ("alpha", "beta", "gamma", "delta")
COMBOS = ("synth_a", "synth_b", "synth_c")
SCHEMA_VERSION = 1


def build(n=40, seed=11):
    """Return an export dict in exactly the shape of ``Store.export()``."""
    rng = np.random.default_rng(seed)
    per = n // len(FAMILIES)
    fams = [f for f in FAMILIES for _ in range(per)]
    while len(fams) < n:
        fams.append(FAMILIES[-1])
    fams = fams[:n]

    # family centres: evidence (higher = favoured) x departure (higher = further from LCDM)
    centre = {"alpha": (2.5, 0.5), "beta": (1.0, 3.0),
              "gamma": (-1.5, 2.0), "delta": (-2.0, 0.2)}

    candidates, measurements, criteria = [], [], []
    for i, fam in enumerate(fams):
        cid = i + 1
        slug = f"synth-{i:02d}-{fam}"
        candidates.append({
            "id": cid, "slug": slug, "name": f"synthetic candidate {i}",
            "source_arxiv_id": None, "family": fam,
            "n_free_params": int(2 + (i % 3)),
            "declares_perturbations": int(fam in ("alpha", "gamma")),
            "is_nested_in_lcdm": int(fam != "delta"),
            "notes": "SYNTHETIC -- not physics", "state": "evaluated",
            "priority": 0, "attempts": 1,
        })
        ev, dep = centre[fam]
        ev = ev + rng.normal(0, 0.7)
        dep = dep + rng.normal(0, 0.5)
        # planted orthogonal axis
        cp = 3.0 + rng.normal(0, 0.8)
        if i == n - 2:                      # the deliberately unstable candidate
            dep += 4.0

        def add(measure_id, value, combo="", source="synthetic.py", status="measured",
                reason=None):
            measurements.append({
                "candidate_id": cid, "combo": combo, "measure_id": measure_id,
                "value": None if status != "measured" else float(value),
                "status": status, "reason": reason, "source": source,
                "recorded_utc": "1970-01-01T00:00:00Z",
            })

        add("n_free_params", 2 + (i % 3))
        add("declares_perturbations", int(fam in ("alpha", "gamma")))
        add("is_nested_in_lcdm", int(fam != "delta"))
        add("constraining_power", cp)        # the planted orthogonal dimension
        for combo in COMBOS:
            add("delta_aic_vs_lcdm", -ev, combo)
            add("delta_bic_vs_lcdm", -ev + rng.normal(0, 0.4), combo)
            add("delta_chi2_vs_lcdm", -ev + rng.normal(0, 0.3), combo)
            w0 = -1.0 + dep * 0.06 + rng.normal(0, 0.01)
            add("w0", w0, combo)
            add("sigma_w0", 0.09 + rng.normal(0, 0.01), combo)
            add("w0_pull_vs_lcdm", abs(w0 + 1) / 0.09, combo)
            add("chi2", 100 + rng.normal(0, 2), combo)
            add("dof", 90, combo)
            add("n_data", 95, combo)
            add("chi2_per_dof", 1.1, combo)
            add("n_extra_params", 2, combo)
        # 3 candidates get the sparse dimension; the other 37 do not have a row at all
        if i < 3:
            add("delta_dic_vs_lcdm", rng.normal(0, 1), COMBOS[0])
        for crit, st in (("C6a", "SOLVED" if fam in ("alpha", "gamma") else "UNMENTIONED"),
                         ("C6b", "UNMENTIONED"),
                         ("C8", "SOLVED" if fam != "delta" else "FAILED")):
            criteria.append({"candidate_id": cid, "criterion_id": crit,
                             "status": st, "evidence": "synthetic",
                             "recorded_utc": "1970-01-01T00:00:00Z"})

    papers = [{"arxiv_id": "SYNTHETIC", "version": None,
               "title": "SYNTHETIC population -- instrument calibration, not physics",
               "abstract": "Generated by cosmoviability/synthetic.py", "authors": "",
               "published": None, "updated": None, "primary_category": None,
               "journal_ref": None, "doi": None, "role": "method",
               "fetched_utc": "1970-01-01T00:00:00Z"}]
    return {
        "schema_version": SCHEMA_VERSION,
        "exported_utc": "1970-01-01T00:00:00Z",
        "registry": {},
        "papers": papers,
        "candidates": candidates,
        "queue": [{"state": "evaluated", "n": len(candidates)}],
        "measurements": measurements,
        "criterion_profiles": criteria,
        "refusals": [],
        "SYNTHETIC": True,
        "WARNING": "This export contains NO real measurements. It exists to prove "
                   "the projection machinery works on a population with planted "
                   "structure. Never cite a number derived from it.",
    }


PLANTED = {
    "families": list(FAMILIES),
    "discriminating_pair_hint": "evidence_vs_lcdm x departure_from_lcdm",
    "orthogonal_dimension": "constraining_power",
    "sparse_dimension": "delta_dic_vs_lcdm",
    "unstable_candidate_index": "n-2",
}


if __name__ == "__main__":
    e = build()
    print(f"SYNTHETIC export: {len(e['candidates'])} candidates, "
          f"{len(e['measurements'])} measurements, "
          f"{len(e['criterion_profiles'])} criteria")
    print("planted:", PLANTED)
