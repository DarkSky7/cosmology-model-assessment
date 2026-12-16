"""The navigable space: dimensions, coverage, projections, and their losses.

WHY THE POINT IS NOT THE MODEL
------------------------------
``refusals.REFUSALS['single_combination_verdict']`` says it: "DESI's evolving
dark-energy significance moves 2.8 -> 4.2 sigma on the SNe sample alone, so no
verdict may rest on one combination (C5)".  A model therefore has no bare ``w0``
-- it has ``w0`` *given a dataset combination*.  Writing a model's w0 without its
combination would reproduce, as a data structure, exactly the error the spec
forbids in prose.

So this module exposes **two spaces**, and never mixes their axes:

``configuration``  point = (model, dataset combination).  Real measurements.
                   This is the statistically populated space (12 points from the
                   two control models x six combinations).
``candidate``      point = model.  Only aggregate/candidate-level quantities live
                   here: the declared composite axes and the criteria profile.
                   Currently 2 points, which is too few to support any
                   projection claim -- and the report says so rather than
                   plotting two dots and calling it a map.

Dimensions carry their level; a pair is only ever formed within one level.

THREE LAYERS OF AXES, IN ORDER OF AUTHORITY
-------------------------------------------
1. **Declared axes** (``measures.COMPOSITES``) -- population-independent,
   hand-written formulas with physics-readable labels. Primary basis.
2. **Raw measured dimensions** -- every (measure, combination) that exists.
3. **Data-driven axes** (PCA) -- fitted to this population, explicitly flagged as
   population-relative: adding a point moves the axes, so a PCA coordinate is not
   a coordinate.

WHY A HIGH-DIMENSIONAL SPACE IS FORCED
--------------------------------------
This project already refuses ``viability_score``: "no single scalar; the
deliverable is a set of measured statements".  If a candidate cannot be reduced
to one number, any 2-D picture is a lossy view, and the honest deliverable is the
view **plus an account of what the view cannot show**.  ``information_loss()``
is that account; it is attached to every reported best view.

DIMENSION SELECTION, AND WHY IT IS AUDITED RATHER THAN ANSWERED
---------------------------------------------------------------
For every pair we report separate, separately-meaningful numbers:

  ``coverage``        fraction of entities present on both axes
  ``abs_r``           linear redundancy (a pair near |r|=1 is a 1-D blob in a 2-D frame)
  ``discrimination``  Fisher ratio between/within class scatter. ``None`` + a
                      reason when the class set cannot support it -- a fabricated
                      Fisher number on a degenerate class set is precisely the
                      failure mode this project exists to catch.
  ``salience``        geometric mean of the two coefficients of variation
                      (dimensionless, so mixed units compare)

``score = discrimination * (1-|r|) * coverage`` when discrimination exists, else
``salience * (1-|r|) * coverage``, with ``score_basis`` naming which.  A reader
can re-sort by any component.

``rank_stability()`` is the real answer to "which pair should I trust": it ranks
entities in the top-k pairs and reports each one's rank *range*.  An entity whose
rank moves 1 -> 7 between defensible views has no position in this space yet, and
reporting the range instead of the rank is the finding.
"""

from __future__ import annotations

import math
import numpy as np

from . import measures as _meas

MISSING = None
LEVELS = ("configuration", "candidate")

# Ordinal encoding of criterion status: an ordering of *how addressed* a
# criterion is, NOT of how good the model is. FAILED gets -1 because
# addressed-and-false is informative. The sign is a convention, recorded here so
# nobody has to guess.
CRITERION_ORDINAL = {
    "SOLVED": 2.0, "SIDESTEPPED": 1.0, "ASSUMED": 1.0,
    "UNMENTIONED": 0.0, "FAILED": -1.0,
}


class Dimension:
    __slots__ = ("id", "label", "kind", "family", "direction", "unit", "reading", "level")

    def __init__(self, id, label, kind, family, direction, unit, reading, level):
        assert level in LEVELS, f"bad level {level!r}"
        self.id, self.label, self.kind = id, label, kind
        self.family, self.direction = family, direction
        self.unit, self.reading, self.level = unit, reading, level

    def to_dict(self):
        return {k: getattr(self, k) for k in self.__slots__}

    def __repr__(self):
        return f"<Dim {self.id} {self.family}/{self.level}>"


def _measure_dimensions(export):
    """One dimension per (measure, combination) that appears; level from scope."""
    seen = set()
    for row in export["measurements"]:
        seen.add((row["measure_id"], row["combo"] or ""))
    dims = []
    for (mid, combo) in sorted(seen):
        m = _meas.MEASURES[mid]
        level = "configuration" if combo else "candidate"
        did = mid if not combo else f"{mid}@{combo}"
        label = m.label if not combo else f"{m.label} [{combo}]"
        dims.append(Dimension(did, label, "measure", m.family, m.direction,
                              m.unit, m.reading, level))
    return dims


def _composite_dimensions(export):
    present = {r["measure_id"] for r in export["measurements"]}
    dims = []
    for aid in sorted(_meas.COMPOSITES):
        a = _meas.COMPOSITES[aid]
        if not any(r in present for r in a.requires):
            continue
        dims.append(Dimension(aid, a.label, "composite", "composite", a.direction,
                              "dimensionless", f"{a.formula} -- {a.reading}",
                              "candidate"))
    return dims


def _criterion_dimensions(export):
    dims = []
    for cid in sorted({r["criterion_id"] for r in export.get("criterion_profiles", [])}):
        dims.append(Dimension(
            f"criterion:{cid}", f"criterion {cid} status", "criterion", "criterion",
            "higher_better", "ordinal",
            "Ordinal encoding: SOLVED=2, SIDESTEPPED/ASSUMED=1, UNMENTIONED=0, "
            "FAILED=-1. An ordering of how addressed, not of merit.", "candidate"))
    return dims


def _split(dim_id):
    mid, _, combo = dim_id.partition("@")
    return mid, combo


class Space:
    def __init__(self, export, level="configuration"):
        assert level in LEVELS, f"bad level {level!r}"
        self.export = export
        self.level = level
        self.candidates = export["candidates"]
        self.cand = {c["id"]: c for c in self.candidates}

        all_dims = (_composite_dimensions(export) + _measure_dimensions(export)
                    + _criterion_dimensions(export))
        self._dims = [d for d in all_dims if d.level == level]
        self._dim = {d.id: d for d in self._dims}

        # cell store: (cid, dim_id) -> (value, status, reason)
        self._cell = {}
        for r in export["measurements"]:
            did = r["measure_id"] if not r["combo"] else f"{r['measure_id']}@{r['combo']}"
            self._cell[(r["candidate_id"], did)] = (r["value"], r["status"], r["reason"])
        for r in export.get("criterion_profiles", []):
            v = CRITERION_ORDINAL.get(r["status"])
            self._cell[(r["candidate_id"], f"criterion:{r['criterion_id']}")] = (
                v, "measured" if v is not None else "unavailable",
                None if v is not None else f"unmapped criterion status {r['status']!r}")

        # entities
        self._entity = {}
        if level == "configuration":
            for r in export["measurements"]:
                if r["combo"]:
                    key = f"{self.cand[r['candidate_id']]['slug']}@{r['combo']}"
                    self._entity[key] = (r["candidate_id"], r["combo"])
        else:
            for c in self.candidates:
                self._entity[c["slug"]] = (c["id"], None)
        self.entities = list(self._entity)
        self._composite_cache = {}

        # A combination-scoped dimension can only ever be observed on the entities
        # of ITS combination, so a global denominator would wrongly exclude every
        # one of them.  Coverage is therefore relative to the applicable entities.
        self._by_combo = {}
        for e, (_cid, combo) in self._entity.items():
            self._by_combo.setdefault(combo, []).append(e)

    # -- dimensions ------------------------------------------------------
    @property
    def dimensions(self):
        return self._dims

    def dim(self, dim_id):
        if dim_id not in self._dim:
            raise KeyError(f"{dim_id!r} is not a dimension of the {self.level} space "
                           f"(have {len(self._dims)})")
        return self._dim[dim_id]

    def dim_ids(self):
        return [d.id for d in self._dims]

    def dims_by_family(self, family):
        return [d.id for d in self._dims if d.family == family]

    # -- values ----------------------------------------------------------
    def value(self, entity, dim_id):
        """(value, status, reason) for one cell. Never invents a value."""
        d = self.dim(dim_id)
        cid, combo = self._entity[entity]
        if d.kind == "composite":
            return self._composite(cid, dim_id)
        if d.kind == "criterion":
            return self._cell.get((cid, dim_id), (None, "unavailable", "no criterion row"))
        mid, cmb = _split(dim_id)
        if combo is not None:
            if cmb and cmb != combo:
                return (None, "not_applicable",
                        f"measured on combination {cmb!r}, this entity is {combo!r}")
            return self._cell.get((cid, dim_id if cmb else mid),
                                  (None, "unavailable", "no measurement row"))
        return self._cell.get((cid, mid), (None, "unavailable", "no measurement row"))

    def _raw(self, cid, measure_id):
        """Every measured value of a measure across all combinations."""
        out = []
        for (c, did), (v, st, _r) in self._cell.items():
            if c != cid or st != "measured":
                continue
            if _split(did)[0] == measure_id:
                out.append(v)
        return out

    def _composite(self, cid, axis_id):
        key = (cid, axis_id)
        if key in self._composite_cache:
            return self._composite_cache[key]
        a = _meas.COMPOSITES[axis_id]
        got, reason = None, f"none of {a.requires} is measured for this candidate"
        try:
            if axis_id == "evidence_vs_lcdm":
                v = self._raw(cid, "delta_aic_vs_lcdm")
                if v:
                    got = -max(v)            # worst combination, not best (C5)
            elif axis_id == "parsimony_penalty":
                v = self._raw(cid, "n_free_params")
                if v:
                    got = -v[0]
            elif axis_id == "departure_from_lcdm":
                v = self._raw(cid, "w0_pull_vs_lcdm")
                if v:
                    got = max(v)
            elif axis_id == "w0_spread_across_combos":
                v = [x for x in self._raw(cid, "w0") if x is not None]
                if len(v) >= 2:
                    got = max(v) - min(v)
                elif v:
                    reason = "only one combination has w0; spread is undefined"
            elif axis_id == "agreement_with_published_precision":
                v = [x for x in self._raw(cid, "sigma_ratio_vs_published") if x and x > 0]
                if v:
                    got = 1.0 - float(np.mean([abs(math.log(x)) for x in v]))
            elif axis_id == "constraining_power":
                v = self._raw(cid, "constraining_power")
                if v:
                    got = min(v)
        except Exception as e:               # a composite may never crash a view
            got, reason = None, f"composite raised {type(e).__name__}: {e}"
        res = (got, "measured", None) if got is not None else (None, "unavailable", reason)
        self._composite_cache[key] = res
        return res

    # -- matrices --------------------------------------------------------
    def column(self, dim_id):
        return [self.value(e, dim_id)[0] for e in self.entities]

    def _fcol(self, dim_id):
        return np.array([np.nan if v is None else float(v)
                         for v in self.column(dim_id)], dtype=float)

    def applicable_entities(self, dim_id):
        """Entities on which this dimension is even definable."""
        combo = _split(dim_id)[1]
        return self._by_combo.get(combo, []) if combo else list(self.entities)

    def coverage(self, dim_ids=None):
        dim_ids = dim_ids or self.dim_ids()
        n = len(self.entities)
        per_dim, per_entity, status_mix = {}, {}, {}
        for did in dim_ids:
            applic = self.applicable_entities(did)
            k, mix, vals = 0, {}, []
            for e in applic:
                v, st, _ = self.value(e, did)
                mix[st] = mix.get(st, 0) + 1
                if v is not None:
                    k += 1
                    vals.append(float(v))
            # A dimension with no variation carries no information and must not be
            # offered as an axis: a "2-D view" with a constant axis is a 1-D plot
            # wearing a 2-D frame, and it scored top in the first demo run because
            # zero within-class scatter inflates the Fisher ratio.
            constant = len(vals) >= 2 and max(vals) - min(vals) == 0.0
            per_dim[did] = {"n": k, "n_applicable": len(applic),
                            "coverage": k / len(applic) if applic else 0.0,
                            "constant": constant, "status": mix}
            status_mix[did] = mix
        for e in self.entities:
            applic = [d for d in dim_ids if e in self.applicable_entities(d)]
            k = sum(1 for did in applic if self.value(e, did)[0] is not None)
            per_entity[e] = {"n": k, "n_applicable": len(applic),
                             "coverage": k / len(applic) if applic else 0.0,
                             "candidate": self._entity[e][0],
                             "combo": self._entity[e][1]}
        return {"level": self.level, "n_entities": n,
                "n_independent_candidates": len({c for c, _ in self._entity.values()}),
                "per_dimension": per_dim, "per_entity": per_entity,
                "status_mix": status_mix}

    @staticmethod
    def eligible_dims(cov, min_coverage=0.5):
        """Coverage AND variation: a constant axis is not a dimension."""
        return [d for d, v in cov["per_dimension"].items()
                if v["coverage"] >= min_coverage and not v.get("constant")]

    @staticmethod
    def constant_dims(cov):
        return sorted(d for d, v in cov["per_dimension"].items() if v.get("constant"))

    @staticmethod
    def plottable_entities(cov, min_coverage=0.5):
        return [e for e, v in cov["per_entity"].items() if v["coverage"] >= min_coverage]

    def matrix(self, dim_ids, entities):
        M = np.full((len(entities), len(dim_ids)), np.nan)
        for j, did in enumerate(dim_ids):
            for i, e in enumerate(entities):
                v = self.value(e, did)[0]
                if v is not None:
                    M[i, j] = v
        return M

    # -- statistics ------------------------------------------------------
    @staticmethod
    def _cv(vals):
        x = np.array([v for v in vals if v is not None and np.isfinite(v)], float)
        if x.size < 2:
            return MISSING
        mu = x.mean()
        if abs(mu) < 1e-12:
            return MISSING          # dimensionless ratio undefined at zero mean
        return float(x.std(ddof=1) / abs(mu))

    @staticmethod
    def _fisher2d(P, labels):
        classes = {}
        for p, lab in zip(P, labels):
            if lab is None:
                continue
            classes.setdefault(lab, []).append(p)
        usable = {k: np.array(v) for k, v in classes.items() if len(v) >= 2}
        if len(usable) < 2:
            return None, (f"needs >=2 classes with >=2 members each; have "
                          f"{len(classes)} class(es), largest usable set "
                          f"{max([len(v) for v in classes.values()], default=0)}")
        allp = np.vstack(list(usable.values()))
        mu = allp.mean(axis=0)
        sb = sum(len(v) * float(((v.mean(axis=0) - mu) ** 2).sum()) for v in usable.values())
        sw = sum(float(((v - v.mean(axis=0)) ** 2).sum()) for v in usable.values())
        if sw <= 0:
            return None, "within-class scatter is zero"
        return sb / sw, None

    def default_class_by(self):
        """The class axis that is declared rather than guessed.

        ``family`` in both spaces. In CONFIGURATION space a candidate contributes
        one entity per combination, so classing by model would make every class a
        singleton and Fisher discrimination structurally undefined (measured: it
        silently fell back to salience for all 33 eligible configurations).
        In CANDIDATE space the families of *evaluated* candidates come from the seed
        file and are declared; the families of *discovered* candidates are a keyword
        heuristic, which the report flags.
        """
        return "family"

    def _class_of(self, entity, class_by):
        cid, _combo = self._entity[entity]
        c = self.cand[cid]
        if class_by == "family":
            return c.get("family") or None
        if class_by == "state":
            return c.get("state")
        if class_by == "model":
            return c.get("name")
        if class_by == "none":
            return None
        raise KeyError(f"unknown class_by {class_by!r}")

    def rank_pairs(self, dim_ids, *, class_by=None, min_coverage=0.5,
                   limit=None, entities=None):
        """Rank every unordered pair of dimensions within this space."""
        class_by = class_by or self.default_class_by()
        entities = entities if entities is not None else self.entities
        cov = self.coverage(dim_ids)
        keep = [d for d in dim_ids
                if cov["per_dimension"][d]["coverage"] >= min_coverage
                and not cov["per_dimension"][d].get("constant")]
        if len(keep) < 2:
            return []
        M = self.matrix(keep, entities)
        cv = [self._cv(M[:, j]) for j in range(M.shape[1])]
        labels = [self._class_of(e, class_by) for e in entities]
        rows = []
        for i in range(len(keep)):
            for j in range(i + 1, len(keep)):
                both = np.isfinite(M[:, i]) & np.isfinite(M[:, j])
                n = int(both.sum())
                if n < 3:
                    continue
                x, y = M[both, i], M[both, j]
                r = 0.0 if (x.std() == 0 or y.std() == 0) else float(np.corrcoef(x, y)[0, 1])
                fish, why = self._fisher2d(np.column_stack([x, y]),
                                           [l for l, b in zip(labels, both) if b])
                sal = (math.sqrt(cv[i] * cv[j])
                       if cv[i] is not None and cv[j] is not None else None)
                applic = set(self.applicable_entities(keep[i])) &                          set(self.applicable_entities(keep[j])) & set(entities)
                cov_pair = n / len(applic) if applic else 0.0
                if fish is not None:
                    score, basis = fish * (1 - abs(r)) * cov_pair, "fisher"
                elif sal is not None:
                    score, basis = sal * (1 - abs(r)) * cov_pair, "salience"
                else:
                    score, basis = None, "undefined"
                rows.append({
                    "a": keep[i], "b": keep[j], "n": n,
                    "coverage": round(cov_pair, 4), "abs_r": round(abs(r), 4),
                    "discrimination": None if fish is None else round(fish, 4),
                    "discrimination_reason": why,
                    "salience": None if sal is None else round(sal, 4),
                    "score": None if score is None else round(score, 6),
                    "score_basis": basis,
                    "level": self.level,
                })
        rows.sort(key=lambda r: (-(r["score"] if r["score"] is not None else -1e9),
                                 -r["coverage"], r["abs_r"]))
        return rows[:limit] if limit else rows

    # -- projections -----------------------------------------------------
    def project(self, dim_a, dim_b, entities=None):
        entities = entities if entities is not None else self.entities
        pts, absent = [], []
        for e in entities:
            va, _sa, ra = self.value(e, dim_a)
            vb, _sb, rb = self.value(e, dim_b)
            if va is None or vb is None:
                absent.append({"entity": e,
                               "reason_a": ra if va is None else None,
                               "reason_b": rb if vb is None else None})
            else:
                cid = self._entity[e][0]
                pts.append({"entity": e, "a": va, "b": vb,
                            "family": self.cand[cid].get("family"),
                            "state": self.cand[cid].get("state")})
        return {"level": self.level, "a": dim_a, "b": dim_b,
                "points": pts, "not_placed": absent}

    def information_loss(self, dim_a, dim_b, dim_ids=None, entities=None):
        """What a 2-D view of (dim_a, dim_b) cannot show, dimension by dimension.

        For every other dimension, regress its column on [1, a, b] over the
        entities where all three are observed and report R^2; ``residual``
        = 1 - R^2 is the fraction of that dimension's variation the view does not
        carry.  Two honesty notes travel with the number:

        * this measures **linear** recoverability only -- a dimension that is a
          curved function of the pair will score as lost even if it is visible to
          the eye;
        * it is computed on complete cases, whose count is reported, because
          imputing missing cells would manufacture structure.
        """
        entities = entities if entities is not None else self.entities
        dim_ids = dim_ids or self.dim_ids()
        base = np.column_stack([self._fcol_ent(dim_a, entities),
                                self._fcol_ent(dim_b, entities)])
        out = []
        for did in dim_ids:
            if did in (dim_a, dim_b):
                continue
            y = self._fcol_ent(did, entities)
            ok = np.isfinite(y) & np.isfinite(base).all(axis=1)
            n = int(ok.sum())
            if n < 4:
                out.append({"dimension": did, "n": n, "r2": None, "residual": None,
                            "note": "too few complete cases (<4)"})
                continue
            yv = y[ok]
            if yv.std() == 0:
                out.append({"dimension": did, "n": n, "r2": None, "residual": None,
                            "note": "dimension is constant on this subset"})
                continue
            A = np.column_stack([np.ones(n), base[ok]])
            beta, *_ = np.linalg.lstsq(A, yv, rcond=None)
            resid = yv - A @ beta
            ss_res = float((resid ** 2).sum())
            ss_tot = float(((yv - yv.mean()) ** 2).sum())
            r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else None
            out.append({"dimension": did, "n": n,
                        "r2": None if r2 is None else round(r2, 4),
                        "residual": None if r2 is None else round(1 - r2, 4),
                        "r2_full": None if r2 is None else r2,
                        "residual_full": None if r2 is None else 1 - r2,
                        "note": None})
        scored = sorted([r for r in out if r["residual"] is not None],
                        key=lambda r: -r["residual"])
        return {
            "level": self.level, "view": [dim_a, dim_b],
            "note": "linear recoverability on complete cases; a 'lost' dimension "
                    "is one that is not a linear combination of the two axes, not "
                    "one that is invisible",
            "worst_preserved": scored[:5],
            "mean_residual": (round(float(np.mean([r["residual"] for r in scored])), 4)
                              if scored else None),
            # unrounded, so an independent implementation can be compared to ~1e-9
            # instead of to this report's display rounding
            "mean_residual_full": (float(np.mean([r["residual_full"] for r in scored]))
                                   if scored else None),
            # When nothing is scorable the view's losses are unknown, and that must be
            # said out loud: this project's contract is that a view ships WITH its
            # losses, so an unquantifiable loss is a result, not an empty panel.
            "loss_unavailable": (None if scored else
                                 f"no dimension reaches the 4 complete cases required, so "
                                 f"the losses of this view CANNOT be quantified. Report "
                                 f"the view only together with this statement."),
            "unscorable": [r for r in out if r["residual"] is None],
        }

    def _fcol_ent(self, dim_id, entities):
        return np.array([np.nan if self.value(e, dim_id)[0] is None
                         else float(self.value(e, dim_id)[0]) for e in entities], float)

    def pca(self, dim_ids, entities=None, k=4):
        """Population-relative basis. Complete cases only; no imputation."""
        entities = entities if entities is not None else self.entities
        M = self.matrix(dim_ids, entities)
        ok_rows = np.isfinite(M).all(axis=1)
        n_used = int(ok_rows.sum())
        if n_used < 3:
            return {"error": f"need >=3 complete cases across all {len(dim_ids)} "
                             f"dimensions; have {n_used}",
                    "n_complete_cases": n_used, "n_dimensions": len(dim_ids),
                    "level": self.level}
        X = M[ok_rows]
        mu, sd = X.mean(axis=0), X.std(axis=0, ddof=1)
        sd[sd == 0] = 1.0
        Z = (X - mu) / sd
        _U, S, Vt = np.linalg.svd(Z, full_matrices=False)
        var = S ** 2 / (n_used - 1)
        frac = var / var.sum()
        comps = []
        for c in range(min(k, len(frac))):
            load = Vt[c]
            order = np.argsort(-np.abs(load))
            comps.append({"component": c + 1,
                          "variance_explained": round(float(frac[c]), 4),
                          "cumulative": round(float(frac[:c + 1].sum()), 4),
                          "top_loadings": [{"dimension": dim_ids[j],
                                            "loading": round(float(load[j]), 4)}
                                           for j in order[:5]]})
        return {
            "level": self.level, "n_complete_cases": n_used,
            "n_dimensions": len(dim_ids),
            "cases": [entities[i] for i in np.where(ok_rows)[0]],
            "components": comps, "population_relative": True,
            "warning": "PCA axes are fitted to THIS population; they are not stable "
                       "coordinates and must be recomputed whenever an entity is "
                       "added. Declared axes are primary for that reason.",
        }

    # -- view sensitivity ------------------------------------------------
    def rank_stability(self, dim_ids, *, k=6, class_by=None, min_coverage=0.5):
        """How much an entity's standing depends on WHICH view you choose."""
        class_by = class_by or self.default_class_by()
        pairs = [p for p in self.rank_pairs(dim_ids, class_by=class_by,
                                            min_coverage=min_coverage, limit=k)
                 if p["score"] is not None]
        if len(pairs) < 2:
            return {"level": self.level,
                    "error": "fewer than 2 scored pairs; nothing to compare",
                    "n_pairs": len(pairs)}
        views = []
        for p in pairs:
            da, db = self.dim(p["a"]), self.dim(p["b"])
            sign_a = -1.0 if da.direction == "lower_better" else 1.0
            sign_b = -1.0 if db.direction == "lower_better" else 1.0
            ca = self._fcol(p["a"]) * sign_a
            cb = self._fcol(p["b"]) * sign_b
            ok = np.isfinite(ca) & np.isfinite(cb)
            if ok.sum() < 3:
                continue
            comp = np.where(ok, ca + cb, np.nan)
            order = [self.entities[i] for i in np.argsort(-comp)
                     if np.isfinite(comp[i])]
            views.append({"view": [p["a"], p["b"]], "score": p["score"],
                          "score_basis": p["score_basis"], "ranking": order})
        if len(views) < 2:
            return {"level": self.level, "error": "fewer than 2 usable views",
                    "n_pairs": len(pairs)}
        ranks = {}
        for v in views:
            for pos, e in enumerate(v["ranking"], start=1):
                ranks.setdefault(e, []).append(pos)
        stability = [{"entity": e, "best": min(rs), "worst": max(rs),
                      "range": max(rs) - min(rs), "ranks": rs, "n_views": len(rs)}
                     for e, rs in ranks.items()]
        stability.sort(key=lambda r: (-r["range"], r["best"]))

        def spearman(a, b):
            common = [x for x in a if x in b]
            if len(common) < 3:
                return None
            ra = np.array([a.index(x) for x in common], float)
            rb = np.array([b.index(x) for x in common], float)
            ra -= ra.mean(); rb -= rb.mean()
            d = math.sqrt((ra ** 2).sum() * (rb ** 2).sum())
            return float((ra * rb).sum() / d) if d else None

        agree = [spearman(views[i]["ranking"], views[j]["ranking"])
                 for i in range(len(views)) for j in range(i + 1, len(views))]
        agree = [a for a in agree if a is not None]
        return {
            "level": self.level, "views": views, "n_views": len(views),
            "rank_stability": stability,
            "mean_spearman_between_views": round(float(np.mean(agree)), 4) if agree else None,
            "reading": "an entity whose rank range spans many positions has no "
                       "position in this space yet; report the range, not the rank",
        }

    # -- whole-space report ---------------------------------------------
    def report(self, *, min_coverage=0.5, class_by=None, top_k=8):
        class_by = class_by or self.default_class_by()
        ids = self.dim_ids()
        cov = self.coverage(ids)
        elig = self.eligible_dims(cov, min_coverage)
        plottable = self.plottable_entities(cov, min_coverage)
        ents = plottable or self.entities
        pairs = (self.rank_pairs(elig, class_by=class_by, min_coverage=min_coverage,
                                 limit=top_k, entities=ents) if len(elig) >= 2 else [])
        best = pairs[0] if pairs else None
        members = {}
        for e in ents:
            members[str(self._class_of(e, class_by))] = \
                members.get(str(self._class_of(e, class_by)), 0) + 1
        # Is the class axis a fact or a keyword guess?  A family is DECLARED when it
        # came from data/queue-seeds.json and HEURISTIC when it came from the
        # discovery keyword rule (or from nothing at all).
        fams = {self.cand[c].get("family") for c, _ in self._entity.values()}
        notes = " ".join((self.cand[c].get("notes") or "")
                         for c, _ in self._entity.values())
        heuristic = (any(f in (None, "", "unclassified") for f in fams)
                     or "KEYWORD HEURISTIC" in notes)
        return {
            "level": self.level,
            "n_entities": len(self.entities),
            "class_members": dict(sorted(members.items())),
            "class_degenerate": any(v < 2 for v in members.values()) or len(members) < 2,
            "class_provenance": "heuristic" if heuristic else "declared",
            "n_dimensions_total": len(ids),
            "n_dimensions_eligible": len(elig),
            "coverage_threshold": min_coverage,
            "class_by": class_by,
            "class_by_is_declared": class_by in ("model", "state"),
            "coverage": cov,
            "eligible_dimensions": elig,
            "excluded_constant_dimensions": self.constant_dims(cov),
            "plottable_entities": plottable,
            "unplaceable_entities": sorted(set(self.entities) - set(plottable)),
            "top_pairs": pairs,
            "best_view": best,
            "best_view_information_loss": (
                self.information_loss(best["a"], best["b"], elig, ents) if best else None),
            "rank_stability": (self.rank_stability(elig, class_by=class_by,
                                                   min_coverage=min_coverage, k=top_k)
                               if len(elig) >= 2 else None),
            "pca": self.pca(elig, ents, k=4) if len(elig) >= 3 else None,
            "independence": self._independence(),
            "sufficiency": self._sufficiency(len(self.entities), len(elig)),
            "refusals_applied": [
                "no scalar viability score (refusals.REFUSALS['viability_score'])",
                "every reported projection carries its linear information loss",
                "unobserved cells are never imputed; complete-case counts are stated",
                "PCA axes are population-relative and labelled as such",
                "axes from different levels are never paired",
            ],
        }

    def _independence(self):
        """Entities are measurements, not samples. Say how many of each there are.

        Six combinations x two models is 12 configurations but only TWO independent
        models: statistics that treat the 12 as 12 samples are pseudo-replicated and
        will report confidence the data do not contain.
        """
        n_ent = len(self.entities)
        n_ind = len({c for c, _ in self._entity.values()})
        return {
            "n_entities": n_ent, "n_independent_candidates": n_ind,
            "pseudo_replicated": n_ind < n_ent,
            "note": (f"{n_ent} entities from {n_ind} independent candidate(s): "
                     f"entity-level statistics describe measurements of the same "
                     f"models under different conditions and must NOT be read as "
                     f"{n_ent} independent samples.") if n_ind < n_ent else
                    f"{n_ent} entities from {n_ind} candidates.",
        }

    def _sufficiency(self, n_entities, n_dims):
        """State plainly whether this space can support a projection claim.

        Judged on **independent candidates**, not entities. Measured failure: with
        the third model added, the configuration space had 21 entities from 3
        independent candidates and this function returned ``sufficient: True``
        ("21 entities across 75 eligible dimensions") while ``_independence()``
        simultaneously reported ``pseudo_replicated: True``. The tool contradicted
        its own doctrine -- exactly the failure it exists to catch. Nineteen of those
        twenty-one entities are repeat measurements of three models.
        """
        n_ind = len({c for c, _ in self._entity.values()})
        if n_dims < 2:
            return {"sufficient": False,
                    "reason": f"{n_entities} candidate(s) but only {n_dims} eligible "
                              f"dimension(s): the population is mostly unmeasured, so "
                              f"nothing can be paired or projected. Fill the queue (or "
                              f"lower --min-coverage, which trades off honestly) before "
                              f"reading anything into this space."}
        if n_ind < 3:
            return {"sufficient": False,
                    "reason": f"{n_ind} independent candidate(s) (from {n_entities} "
                              f"entities): no pair ranking, no PCA, no rank stability, "
                              f"and no class discrimination is computable. The queue is "
                              f"the bottleneck, not the navigation."}
        if n_ind < 12:
            # The loss panel needs 4 complete cases, and a combination-scoped view
            # only ever has as many complete cases as it has candidates measured ON
            # THAT COMBINATION -- so say which combinations can carry a loss number
            # instead of asserting "n < 4" from the candidate count alone (that
            # wording went stale the moment the fourth candidate was evaluated:
            # n_ind = 4 is not "below 4", yet the chosen view still had n = 3).
            per_combo = {c: len(v) for c, v in self._by_combo.items() if c is not None}
            can = sorted(c for c, n in per_combo.items() if n >= 4)
            cannot = sorted(c for c, n in per_combo.items() if n < 4)
            detail = (f"information_loss() needs 4 complete cases per combination: "
                      f"quantifiable on {can or 'none'}")
            if cannot:
                detail += (f"; NOT on {cannot} (fewer than 4 candidates measured "
                           f"there), where a view can be drawn but its losses cannot "
                           f"be quantified")
            return {"sufficient": "marginal",
                    "reason": f"{n_ind} independent candidates across {n_entities} "
                              f"entities. A pair ranking is now computable; {detail}. "
                              f"Treat any ordering as provisional and lean on the "
                              f"declared axes, not the score.", "per_combo": per_combo}
        return {"sufficient": True,
                "reason": f"{n_ind} independent candidates across {n_entities} entities."}
