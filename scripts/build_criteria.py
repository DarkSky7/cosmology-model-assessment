"""Stage 3 driver: assemble, validate and publish the obstacle ledger.

Reads the measurement reports (control_fits, stage2_cmb, mcmc_posterior), builds
`reports/criteria.json` in the CRITERIA.md section-4 shape, then *validates it and
scans every shipped report* for forbidden assertions. Non-zero exit if anything fails,
so this can gate a release rather than decorate one.

The ledger is only as good as its weakest row, so two rows are computed rather than
asserted:
  C7  prior-dominated?  measured as prior_width / 68% posterior width (worst parameter)
  C9  are quoted sigmas real?  measured as the number of non-quadratic axes the
      harness refused to quote a sigma on

Run: .venv/Scripts/python.exe scripts/build_criteria.py
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import run_fit as RF  # noqa: E402
from cosmoviability import refusals as R  # noqa: E402

REPORTS = os.path.join(ROOT, "reports")
OUT = os.path.join(REPORTS, "criteria.json")

SCANNED = ("control_fits.md", "stage2_cmb.md", "mcmc_posterior.md", "growth.md")


def load(name):
    path = os.path.join(REPORTS, name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _refusal_bullets(path):
    """Extract the names a report lists under '## Refused by this report'.

    Validated against the closed set, because a typo'd or invented refusal name would
    otherwise read as a refusal while refusing nothing.
    """
    names = []
    inside = False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.lower().startswith("## refused by this report"):
                inside = True
                continue
            if inside:
                if s.startswith("##") or (s and not s.startswith("-")):
                    if not s.startswith("-"):
                        break
                if s.startswith("- "):
                    names.append(s[2:].strip())
    return names


def posterior_usable(mcmc):
    """A sampled posterior may be quoted only with convergence diagnostics that pass."""
    if not mcmc:
        return False, "no MCMC report"
    rm1 = mcmc.get("Rminus1") or {}
    need = [rm1.get("w"), rm1.get("wa")]
    if any(v is None or v >= 0.05 for v in need):
        return False, "R-1 not < 0.05 for w and wa (%s)" % (rm1,)
    if (mcmc.get("min_ESS") or 0) < 500:
        return False, "min ESS %s < 500" % mcmc.get("min_ESS")
    return True, "R-1 < 0.05 and min ESS %d" % mcmc["min_ESS"]


def main():
    control = load("control_fits.json")
    stage2 = load("stage2_cmb.json")
    mcmc = load("mcmc_posterior.json")
    growth = load("growth.json")

    if not control and not stage2:
        raise SystemExit("no measurement reports found -- run run_fit.py / run_cmb_fits.py")

    fits = {}
    for rep in (control, stage2):
        if rep:
            fits.update(rep.get("fits") or {})
    combos = sorted(fits)

    post_ok, post_why = posterior_usable(mcmc)
    led = R.build_ledger(fits, combos, posterior=(mcmc if post_ok else None),
                         growth=growth)

    # ---- C7 computed, not asserted: prior width vs 68% posterior width
    if post_ok and mcmc.get("posterior"):
        worst = None
        for p, v in mcmc["posterior"].items():
            if "error" in v or p not in RF.BOUNDS:
                continue
            lo, hi = RF.BOUNDS[p]
            width = v["hi68"] - v["lo68"]
            if width <= 0:
                continue
            ratio = (hi - lo) / width
            if worst is None or ratio < worst[1]:
                worst = (p, ratio)
        if worst:
            for row in led["criteria"]:
                if row["id"] == "C7":
                    row["measured"] = float(worst[1])
                    row["note"] = ("prior/posterior width = %.1f for the tightest "
                                   "parameter (%s): not prior-dominated"
                                   % (worst[1], worst[0]))
                    if worst[1] < 3.0:
                        row["status"] = "SIDESTEPPED"
                        row["note"] = ("prior/posterior width = %.1f for %s: the prior "
                                       "is comparable to the posterior, so the interval "
                                       "is labelled uninformative"
                                       % (worst[1], worst[0]))
    else:
        for row in led["criteria"]:
            if row["id"] == "C7":
                row["note"] = "posterior unavailable (%s): prior-domination not measured" % post_why
                row["status"] = "SIDESTEPPED"

    # ---- C9 computed: how many axes did the harness refuse to quote a sigma on?
    suppressed = []
    for key, f in fits.items():
        if "error" in f:
            continue
        for p, meta in (f.get("unreliable") or {}).items():
            suppressed.append("%s:%s=%s" % (key, p, meta))
    for row in led["criteria"]:
        if row["id"] == "C9":
            row["measured"] = float(len(suppressed))
            row["evidence"] = ("%d non-quadratic/bounded parameter axes had their sigma "
                               "suppressed rather than quoted: %s"
                               % (len(suppressed), ", ".join(suppressed[:6]) or "none"))

    # ---- C5 computed: every combination present, none selected
    for row in led["criteria"]:
        if row["id"] == "C5":
            row["evidence"] = ("%d combinations fitted and all reported: %s"
                               % (len(combos), ", ".join(combos)))

    violations = R.validate_ledger(led)

    # ---- scan the human-readable reports for forbidden assertions
    text_hits = []
    bad_refusal_names = []
    for name in SCANNED:
        path = os.path.join(REPORTS, name)
        if not os.path.exists(path):
            continue
        with open(path, encoding="utf-8") as fh:
            for rule, line_no, line in R.scan_report_text(fh.read()):
                text_hits.append({"file": name, "rule": rule, "line": line_no,
                                  "text": line})
        for nm in _refusal_bullets(path):
            if nm not in R.REFUSALS:
                bad_refusal_names.append("%s: %r" % (name, nm))

    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(led, fh, indent=2)

    print("wrote %s" % OUT)
    print("posterior usable: %s (%s)" % (post_ok, post_why))
    print("verdict: %s" % led["verdict"])
    for row in led["criteria"]:
        print("  %-3s %-12s %s" % (row["id"], row["status"], row.get("evidence") or ""))
    print("refusals: %s" % ", ".join(led["refusals"]))
    if violations:
        print("\nLEDGER VIOLATIONS:")
        for v in violations:
            print("  - %s" % v)
    if text_hits:
        print("\nREPORT TEXT VIOLATIONS:")
        for h in text_hits:
            print("  - %(file)s:%(line)d [%(rule)s] %(text)s" % h)
    if bad_refusal_names:
        print("\nUNKNOWN REFUSAL NAMES IN REPORTS:")
        for b in bad_refusal_names:
            print("  - %s" % b)
    if not violations and not text_hits and not bad_refusal_names:
        print("\nRESULT: LEDGER VALID, REPORTS CLEAN")
        return 0
    print("\nRESULT: VIOLATIONS PRESENT")
    return 1


if __name__ == "__main__":
    sys.exit(main())
