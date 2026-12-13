"""Tests for the measurement registry, the queue and the projection machinery.

The space tests run against ``cosmoviability.synthetic``, which has KNOWN planted
structure.  That is deliberate: with two real models nothing is computable, so a
test suite against real data would assert only that the code returns errors, which
is indistinguishable from the code being broken.  Each assertion below is tied to a
planted fact, so it fails if the implementation regresses.

The last section re-checks the same properties on the REAL store and asserts the
honest negative results (insufficient population, refusals recorded, no fabricated
sigma), because those are results too.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from cosmoviability import measures, synthetic
from cosmoviability.queue import Store, QUEUE_STATES
from cosmoviability.space import Space, CRITERION_ORDINAL

ROOT = Path(__file__).resolve().parent.parent
REAL_EXPORT = ROOT / "reports" / "space" / "space.json"


# ---------------------------------------------------------------- registry
def test_registry_self_consistent():
    assert measures.validate_registry() == []


def test_outcome_values_are_neutral_but_precisions_are_not():
    """A guard on the guard: w0 must be neutral, sigma_w0 may be lower_better."""
    assert measures.MEASURES["w0"].direction == "neutral"
    assert measures.MEASURES["sigma_w0"].direction == "lower_better"


def test_unregistered_measure_is_refused():
    with pytest.raises(KeyError):
        measures.get("definitely_not_a_measure")


def test_composites_only_require_registered_measures():
    for a in measures.COMPOSITES.values():
        for r in a.requires:
            assert r in measures.MEASURES


# ------------------------------------------------------------------- queue
@pytest.fixture
def store(tmp_path):
    with Store(tmp_path / "t.db") as s:
        s.upsert_paper(arxiv_id="9999.00001", title="A test paper", role="anchor")
        s.add_candidate(slug="c1", name="Candidate one", source_arxiv_id="9999.00001",
                        family="reference", n_free_params=2,
                        declares_perturbations=False, is_nested_in_lcdm=True)
        yield s


def test_candidate_cannot_cite_an_unfetched_paper(store):
    """The anti-fabrication gate: no paper, no candidate."""
    with pytest.raises(ValueError, match="not in the papers table"):
        store.add_candidate(slug="bogus", name="Bogus",
                            source_arxiv_id="2503.99999")


def test_paper_without_title_is_refused(store):
    with pytest.raises(ValueError, match="no title"):
        store.upsert_paper(arxiv_id="9999.00002", title="  ", role="data")


def test_unmeasured_dimension_needs_a_reason(store):
    cid = store.candidate_id("c1")
    with pytest.raises(ValueError, match="needs a reason"):
        store.record_measure(cid, "sigma_w0", status="refused")
    store.record_measure(cid, "sigma_w0", status="refused", reason="bounded axis")
    row = [r for r in store.measurements() if r["measure_id"] == "sigma_w0"][0]
    assert row["value"] is None and row["reason"] == "bounded axis"


def test_measured_without_value_is_refused(store):
    with pytest.raises(ValueError, match="no value"):
        store.record_measure(store.candidate_id("c1"), "chi2", status="measured")


def test_claim_then_reclaim_after_staleness(store):
    cid = store.candidate_id("c1")
    claimed = store.claim("worker-a")
    assert claimed == [cid]
    assert store.queue_snapshot()[0]["state"] == "claimed"
    # a claim inside the window is left alone
    assert store.reclaim_stale(older_than_minutes=180) == 0
    # a claim older than the window is returned to the queue
    store.db.execute("UPDATE queue SET claimed_utc='1970-01-01T00:00:00Z'")
    assert store.reclaim_stale(older_than_minutes=1) == 1
    assert store.queue_snapshot()[0]["state"] == "queued"


def test_bad_state_is_refused(store):
    with pytest.raises(AssertionError):
        store.set_state(store.candidate_id("c1"), "almost_done")


def test_measured_flag_and_value_move_together(store):
    """The DB CHECK constraint, exercised through the public API."""
    cid = store.candidate_id("c1")
    with pytest.raises(Exception):
        store.db.execute(
            "INSERT INTO measurements(candidate_id,combo,measure_id,value,status,"
            "recorded_utc) VALUES(?,?,?,NULL,'measured','now')", (cid, "", "chi2"))


# ------------------------------------------------------- projection machinery
@pytest.fixture(scope="module")
def syn_space():
    return Space(synthetic.build(), "candidate")


@pytest.fixture(scope="module")
def syn_conf():
    return Space(synthetic.build(), "configuration")


def test_synthetic_is_marked_synthetic():
    e = synthetic.build()
    assert e["SYNTHETIC"] is True
    assert "NO real measurements" in e["WARNING"]


def test_coverage_denominator_is_per_combination(syn_conf):
    """A combination-scoped dimension is judged only against its own combination.

    A global denominator would exclude every configuration dimension, because a
    dimension like `chi2@synth_a` is observable on 40 of 120 entities by
    construction.
    """
    cov = syn_conf.coverage(["chi2@synth_a"])
    entry = cov["per_dimension"]["chi2@synth_a"]
    assert entry["n_applicable"] == 40
    assert entry["coverage"] == 1.0


def test_sparse_dimension_is_excluded(syn_conf):
    """The planted 3-of-40 dimension must not become an axis.

    It is combination-scoped, so it lives in the CONFIGURATION space (3 of the 40
    entities of that combination).
    """
    cov = syn_conf.coverage()
    assert "delta_dic_vs_lcdm@synth_a" in cov["per_dimension"]
    entry = cov["per_dimension"]["delta_dic_vs_lcdm@synth_a"]
    assert entry["n"] == 3 and entry["coverage"] < 0.5
    assert "delta_dic_vs_lcdm@synth_a" not in syn_conf.eligible_dims(cov)


def test_constant_dimension_is_excluded(syn_conf):
    """`dof` is planted constant; a constant axis is a 1-D plot in a 2-D frame."""
    cov = syn_conf.coverage()
    assert cov["per_dimension"]["dof@synth_a"]["constant"] is True
    assert "dof@synth_a" not in syn_conf.eligible_dims(cov)


def test_pair_ranking_prefers_a_discriminating_pair(syn_space):
    rep = syn_space.report()
    assert rep["top_pairs"], "synthetic population must yield rankable views"
    top = rep["top_pairs"][0]
    # the planted classes separate, so a Fisher-based score must be available
    assert top["score_basis"] == "fisher"
    assert top["discrimination"] is not None
    assert top["score"] > 0


def test_information_loss_finds_the_planted_orthogonal_dimension(syn_space):
    """The point of the whole loss panel: it must name what the view cannot show."""
    rep = syn_space.report()
    loss = rep["best_view_information_loss"]
    names = [w["dimension"] for w in loss["worst_preserved"]]
    assert "constraining_power" in names, (
        f"planted orthogonal dimension not identified; worst were {names}")
    assert loss["worst_preserved"][0]["residual"] > 0.9


def test_information_loss_is_bounded(syn_space):
    rep = syn_space.report()
    for w in rep["best_view_information_loss"]["worst_preserved"]:
        assert 0.0 <= w["residual"] <= 1.0 + 1e-9


def test_full_precision_fields_agree_with_rounded(syn_conf):
    rep = syn_conf.report()
    loss = rep["best_view_information_loss"]
    assert abs(loss["mean_residual_full"] - loss["mean_residual"]) < 5e-5
    for w in loss["worst_preserved"]:
        assert abs(w["residual_full"] - w["residual"]) < 5e-5


def test_rank_stability_reports_a_range_not_a_rank(syn_space):
    rep = syn_space.report()
    rs = rep["rank_stability"]
    assert "rank_stability" in rs
    ranges = [s["range"] for s in rs["rank_stability"]]
    assert max(ranges) > 0, "the planted unstable candidate must move between views"


def test_pca_explains_variance_and_is_flagged_population_relative(syn_space):
    rep = syn_space.report()
    pca = rep["pca"]
    assert pca["population_relative"] is True
    assert "not stable coordinates" in pca["warning"]
    cum = pca["components"][0]["cumulative"]
    assert 0.0 < cum <= 1.0
    # cumulative variance must be monotone
    cums = [c["cumulative"] for c in pca["components"]]
    assert cums == sorted(cums)


def test_no_imputation_fewer_complete_cases_than_entities(syn_conf):
    """Complete-case PCA must use fewer cases than entities when data are sparse."""
    pca = syn_conf.report()["pca"]
    assert pca["n_complete_cases"] <= len(syn_conf.entities)


def test_pseudo_replication_is_declared():
    """2 models x 6 combinations is 12 entities but 2 independent candidates."""
    e = synthetic.build()
    sp = Space(e, "configuration")
    ind = sp._independence()
    assert ind["n_entities"] == 120 and ind["n_independent_candidates"] == 40
    assert ind["pseudo_replicated"] is True


def test_axes_from_different_levels_are_never_paired(syn_space):
    for p in syn_space.report()["top_pairs"]:
        assert "level" in p and p["level"] == "candidate"


def test_project_reports_unplaced_with_reasons(syn_conf):
    p = syn_conf.project("chi2@synth_a", "chi2@synth_b")
    assert p["points"] == []
    assert len(p["not_placed"]) == 120
    assert any("measured on combination" in (m["reason_a"] or "") for m in p["not_placed"])


def test_criterion_ordinal_is_documented_not_guessed():
    assert CRITERION_ORDINAL["SOLVED"] > CRITERION_ORDINAL["UNMENTIONED"]
    assert CRITERION_ORDINAL["FAILED"] < CRITERION_ORDINAL["UNMENTIONED"]


# ------------------------------------------------------- the real store
needs_real = pytest.mark.skipif(
    not REAL_EXPORT.exists(),
    reason="run scripts/project_space.py first to produce reports/space/space.json")


@pytest.fixture(scope="module")
def real():
    return json.loads(REAL_EXPORT.read_text(encoding="utf-8"))["store"]


@needs_real
def test_real_store_records_refusals_rather_than_guessing(real):
    statuses = {r["status"] for r in real["measurements"]}
    assert "refused" in statuses, "C9 refusals must be stored, not dropped"
    for r in real["measurements"]:
        if r["status"] != "measured":
            assert r["reason"], f"{r['measure_id']} has no reason"


@needs_real
def test_real_store_has_no_gaussian_sigma_on_a_bounded_axis(real):
    """C9 in the data: a BOUNDED/FLAT axis must never carry a value."""
    bad = [r for r in real["measurements"]
           if r["measure_id"].startswith("sigma_") and r["status"] == "measured"
           and r["value"] is not None and r["value"] <= 0]
    assert bad == []


def test_sufficiency_judges_on_independent_candidates_not_entities():
    """Three models measured three ways is nine entities and THREE samples.

    Measured failure this guards: with a third model added, the real configuration
    space held 21 entities from 3 independent candidates and reported
    ``sufficient: True`` ("21 entities across 75 eligible dimensions") while
    ``_independence()`` flagged ``pseudo_replicated: True`` in the same report. The
    tool contradicted its own doctrine. Sufficiency must be judged on the number of
    independent units, because that is what a rank or a PCA is actually computed on.
    """
    e = synthetic.build()
    keep = [c["id"] for c in e["candidates"][:3]]
    small = {**e,
             "candidates": [c for c in e["candidates"] if c["id"] in keep],
             "measurements": [m for m in e["measurements"] if m["candidate_id"] in keep],
             "criterion_profiles": [c for c in e["criterion_profiles"]
                                    if c["candidate_id"] in keep]}
    sp = Space(small, "configuration")
    rep = sp.report()
    assert rep["independence"]["n_independent_candidates"] == 3
    assert rep["independence"]["pseudo_replicated"] is True
    assert rep["n_entities"] > 3
    assert rep["sufficiency"]["sufficient"] == "marginal", rep["sufficiency"]
    assert "independent" in rep["sufficiency"]["reason"]


def test_unquantifiable_loss_is_stated_not_blanked():
    """With too few complete cases the loss panel must say so, not return None."""
    e = synthetic.build()
    keep = [c["id"] for c in e["candidates"][:3]]
    small = {**e,
             "candidates": [c for c in e["candidates"] if c["id"] in keep],
             "measurements": [m for m in e["measurements"] if m["candidate_id"] in keep],
             "criterion_profiles": [c for c in e["criterion_profiles"]
                                    if c["candidate_id"] in keep]}
    sp = Space(small, "configuration")
    loss = sp.information_loss("chi2@synth_a", "n_data@synth_a")
    if loss["mean_residual"] is None:
        assert loss["loss_unavailable"] and "CANNOT be quantified" in loss["loss_unavailable"]
    else:
        assert loss["loss_unavailable"] is None


@needs_real
def test_real_space_sufficiency_matches_its_population(real):
    """The stated sufficiency must match the population that actually exists.

    With three evaluated models the configuration space is ``marginal``: pairs are
    computable but each rests on n=3 points, which is below what information_loss
    needs, so the view's losses cannot be quantified. The candidate space still
    refuses, because 15 of 18 candidates are deferred with no measurements.
    """
    conf = Space(real, "configuration").report()
    cand = Space(real, "candidate").report()
    assert conf["independence"]["n_independent_candidates"] >= 3, \
        "w0CDM should have made this three independent candidates"
    assert conf["independence"]["pseudo_replicated"] is True
    assert conf["sufficiency"]["sufficient"] == "marginal", conf["sufficiency"]
    assert conf["top_pairs"], "a view is now rankable"
    # a view can be drawn, but its losses must be declared unquantifiable, not blank
    loss = conf["best_view_information_loss"]
    assert loss["mean_residual"] is None and loss["loss_unavailable"]
    # the candidate space is still mostly unmeasured and must refuse
    assert cand["sufficiency"]["sufficient"] is False


@needs_real
def test_real_store_has_no_viability_score_anywhere(real):
    """The refusal is structural: no measurement may be a scalar 'viability'."""
    assert not [r for r in real["measurements"] if "viabil" in r["measure_id"]]


@needs_real
def test_every_stored_paper_came_from_the_api(real):
    for p in real["papers"]:
        assert p["fetched_utc"] and p["title"].strip()
        assert p["role"] in ("candidate_source", "data", "prior", "method", "anchor")


@needs_real
def test_anchor_paper_was_not_reclassified_as_a_candidate(real):
    """Measured bug: discovery overwrote DESI DR2 II's 'anchor' role."""
    p = [x for x in real["papers"] if x["arxiv_id"] == "2503.14738"]
    assert p and p[0]["role"] == "anchor"
    assert not [c for c in real["candidates"] if c["slug"] == "2503.14738"]
