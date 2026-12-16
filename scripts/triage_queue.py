"""Apply the queue triage: which discovered candidates are model specs at all.

The queue's discovery step matches keywords, and the invariant in `docs/SPACE.md` is
that **a paper is not a candidate** -- only a model specification is. Measured
2026-12-16: 12 of the 15 `deferred` candidates were reviews, reanalyses, forecasts
or constraints papers on models defined elsewhere, i.e. the queue was counting
papers as coverage. This script applies the decisions recorded (with reasons) in
`data/queue-triage.json`:

    verdict = "refused"     -> queue state `refused`, reason attached
    verdict = "model_spec"  -> stays `deferred` (no implementation yet) with a
                               reviewed family and the reason it is a real spec

Refusals are recorded with the reason a reader can argue with, and the decision is
made from the stored ABSTRACT, not the title.

Safety: if any non-evaluated candidate has no decision, the script changes nothing
and exits non-zero. A later discovery run therefore cannot silently leave
un-reviewed rows in the queue claiming to be candidates.

Usage: python scripts/triage_queue.py [--db PATH] [--triage PATH] [--dry-run]
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmoviability.queue import Store        # noqa: E402

DEFAULT_DB = ROOT / "data" / "space.db"
DEFAULT_TRIAGE = ROOT / "data" / "queue-triage.json"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--triage", default=str(DEFAULT_TRIAGE))
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    triage = json.loads(Path(args.triage).read_text(encoding="utf-8"))
    decisions = triage["decisions"]
    stamp = triage.get("triaged_utc", "2026-12-16")

    with Store(args.db) as store:
        pending = [c for c in store.candidates()
                   if c["state"] in ("deferred", "queued")]
        missing = [c["slug"] for c in pending if c["slug"] not in decisions]
        if missing:
            print("UNREVIEWED candidates (no decision in %s):" % args.triage,
                  file=sys.stderr)
            for slug in missing:
                print("  -", slug, file=sys.stderr)
            print("\nNothing was changed. Read their abstracts and add a decision "
                  "with a reason before triaging.", file=sys.stderr)
            return 2

        rows = []
        for c in pending:
            slug = c["slug"]
            d = decisions[slug]
            verdict = d["verdict"]
            if verdict not in ("refused", "model_spec"):
                print("bad verdict %r for %s" % (verdict, slug), file=sys.stderr)
                return 2
            if not d.get("reason"):
                print("decision for %s has no reason" % slug, file=sys.stderr)
                return 2
            cid = c["id"]
            reason = d["reason"]
            note = "TRIAGE %s [%s]: %s" % (stamp, verdict, reason)
            state = "refused" if verdict == "refused" else "deferred"
            error = ("refused: %s" % reason) if verdict == "refused" else \
                    ("model specification, no implementation yet: %s" % reason)
            rows.append((slug, verdict, d.get("family") or c.get("family"), state))
            if args.dry_run:
                continue
            store.set_state(cid, state, error=error)
            if d.get("family") and d["family"] != c.get("family"):
                store.db.execute("UPDATE candidates SET family=? WHERE id=?",
                                 (d["family"], cid))
            # keep the notes additive but idempotent
            cur = store.db.execute("SELECT notes FROM candidates WHERE id=?",
                                   (cid,)).fetchone()["notes"] or ""
            if ("TRIAGE %s" % stamp) not in cur:
                store.db.execute("UPDATE candidates SET notes=? WHERE id=?",
                                 ((cur + " " + note).strip(), cid))

        print("%-22s %-11s %-22s %s" % ("slug", "verdict", "family", "queue state"))
        for slug, verdict, family, state in rows:
            print("%-22s %-11s %-22s %s" % (slug, verdict, family, state))

        snap = store.queue_snapshot()
    print("\nqueue:", snap)
    if args.dry_run:
        print("DRY RUN: nothing written")
        return 0
    print("RESULT: triage applied -- %d refused, %d kept as model specs"
          % (sum(1 for r in rows if r[1] == "refused"),
             sum(1 for r in rows if r[1] == "model_spec")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
