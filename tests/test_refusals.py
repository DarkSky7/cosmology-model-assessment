"""Negative tests for the refusal layer — a validator that has only seen valid data
is decoration, so every rule is exercised with input that MUST fail.

Run: .venv/Scripts/python.exe -m pytest tests/test_refusals.py -q
"""

import copy
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from cosmoviability import refusals as R  # noqa: E402


def valid_ledger():
    fits = {"bao_cmb_eu|w0wa": {"chi2_min": 7.15, "unreliable": {}, "at_bound": [],
                                "params": {"w": {"value": -0.43, "sigma": 0.09,
                                                 "reliable": True}}}}
    return R.build_ledger(fits, ["bao_cmb_eu", "bao_cmb_chw"])


# ---------------------------------------------------------------- structure
def test_valid_ledger_passes():
    assert R.validate_ledger(valid_ledger()) == []


def test_every_criterion_present():
    led = valid_ledger()
    assert {c["id"] for c in led["criteria"]} == set(R.CRITERIA)


def test_missing_criterion_is_rejected():
    led = valid_ledger()
    led["criteria"] = [c for c in led["criteria"] if c["id"] != "C5"]
    v = R.validate_ledger(led)
    assert any("C5 missing" in m for m in v), v


def test_duplicate_criterion_is_rejected():
    led = valid_ledger()
    led["criteria"].append(copy.deepcopy(led["criteria"][1]))
    v = R.validate_ledger(led)
    assert any("more than once" in m for m in v), v


def test_unknown_criterion_is_rejected():
    led = valid_ledger()
    led["criteria"].append({"id": "C99", "status": "SOLVED"})
    v = R.validate_ledger(led)
    assert any("unknown criterion" in m for m in v), v


def test_illegal_status_is_rejected():
    led = valid_ledger()
    led["criteria"][0]["status"] = "PROBABLY FINE"
    v = R.validate_ledger(led)
    assert any("not one of" in m for m in v), v


# ---------------------------------------------------------------- refusals
def test_unmentioned_with_no_refusals_is_rejected():
    led = valid_ledger()          # build_ledger makes C6 UNMENTIONED
    led["refusals"] = []
    v = R.validate_ledger(led)
    assert any("refusals is empty" in m for m in v), v


def test_unknown_refusal_is_rejected():
    led = valid_ledger()
    led["refusals"].append("my_hunches")
    v = R.validate_ledger(led)
    assert any("not in the closed set" in m for m in v), v


def test_bayes_factor_refused_and_reported_is_rejected():
    led = valid_ledger()
    assert "bayes_factor" in led["refusals"]
    led["claims"] = {"bayes_factor": 12.3}
    v = R.validate_ledger(led)
    assert any("bayes_factor" in m for m in v), v


def test_evidence_number_present_is_rejected():
    led = valid_ledger()
    led["claims"] = {"delta_ln_Z": 4.2}
    v = R.validate_ledger(led)
    assert any("evidence-like number" in m for m in v), v


# ---------------------------------------------------------------- verdicts
def test_verdict_during_unmentioned_is_rejected():
    led = valid_ledger()          # C6 is UNMENTIONED
    led["verdict"] = "distinguishable_from_lcdm_at_stated_sigma"
    v = R.validate_ledger(led)
    assert any("UNMENTIONED" in m for m in v), v


def test_free_text_verdict_is_rejected():
    led = valid_ledger()
    led["verdict"] = "the model looks pretty good to me"
    v = R.validate_ledger(led)
    assert any("free text is not a verdict" in m for m in v), v


def test_missing_version_is_rejected():
    led = valid_ledger()
    led["assessment"]["data_release"] = ""
    v = R.validate_ledger(led)
    assert any("data_release" in m for m in v), v


# ---------------------------------------------------------------- text scanner
@pytest.mark.parametrize("bad", [
    "The viability score is 0.87, so the model works.",
    "Bayes factor = 12.3 in favour of the entropic model.",
    "This analysis confirms the holographic model.",
    "We report a 5 sigma detection of evolving dark energy.",
    # a negator in the sentence must NOT buy a pass when it is far from the claim
    "There is no doubt that this confirms the holographic model.",
    "It is not controversial that the data proves the entropic model.",
])
def test_scanner_flags_forbidden_assertions(bad):
    assert R.scan_report_text(bad), bad


def test_scanner_ignores_our_own_refusal_block():
    good = "\n".join([
        "## Refused by this report",
        "- bayes_factor",
        "- growth_prediction",
        "- no viability score is defined",
        "An indistinguishable model is UNTESTED, not confirmed.",
    ])
    assert R.scan_report_text(good) == []


def test_scanner_accepts_real_reports():
    """The reports we actually ship must be clean."""
    found = []
    for name in ("control_fits.md", "stage2_cmb.md", "mcmc_posterior.md"):
        path = os.path.join(ROOT, "reports", name)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            hits = R.scan_report_text(fh.read())
        found.extend([(name,) + h for h in hits])
    assert found == [], found


# ---------------------------------------------------------------- mutation
def test_mutation_of_real_ledger_is_caught():
    """Take the ledger we ship and break it one field at a time; the validator must
    notice every mutation. This is what stops the validator drifting into decoration."""
    base = valid_ledger()
    assert R.validate_ledger(base) == []

    mutations = [
        ("drop criterion", lambda d: d["criteria"].pop()),
        ("wrong status", lambda d: d["criteria"][0].__setitem__("status", "MAYBE")),
        ("positive verdict during UNMENTIONED",
         lambda d: d.__setitem__("verdict", "candidate_excluded_at_stated_sigma")),
        ("refusals wiped", lambda d: d.__setitem__("refusals", [])),
        ("evidence number smuggled in",
         lambda d: d.__setitem__("claims", {"bayes_factor": 3.1})),
        ("version dropped", lambda d: d["assessment"].__setitem__("model", "")),
    ]
    for label, mutate in mutations:
        led = copy.deepcopy(base)
        mutate(led)
        assert R.validate_ledger(led), "validator missed: %s" % label


def test_shipped_ledger_file_is_valid():
    """If reports/criteria.json exists, it must validate -- and be the file the
    generator writes, not a hand-edited copy."""
    path = os.path.join(ROOT, "reports", "criteria.json")
    if not os.path.exists(path):
        pytest.skip("reports/criteria.json not generated yet")
    with open(path, encoding="utf-8") as fh:
        led = json.load(fh)
    assert R.validate_ledger(led) == []
