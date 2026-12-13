"""Query the evaluation space from a shell or an agent (the "from inside" interface).

The HTML navigator is for a human; this is the same space for a program.  Every
subcommand reads ``data/space.db`` and prints JSON or a table, so an agent can ask
"which dimensions are eligible", "rank the views", "what is at w0=... in the bao
configuration" without writing pandas.

Subcommands:
  queue                 queue state + candidate list
  papers                the paper queue, with verification provenance
  dims                  dimensions, by level, with coverage and status mix
  top [--level] [--k]   ranked views with their components
  loss A B [--level]    information loss of a chosen pair
  points A B [--level]  the placed points (and the unplaced with reasons)
  show ENTITY           every measurement recorded for one entity
  check                 consistency checks over the store (exit 1 on failure)

Examples
  python scripts/navigate_space.py dims --level candidate
  python scripts/navigate_space.py top --level candidate --k 5
  python scripts/navigate_space.py loss w0_spread_across_combos criterion:C8 --level candidate
  python scripts/navigate_space.py show w0wa_cpl@bao_cmb_eu
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmoviability import measures          # noqa: E402
from cosmoviability.queue import Store       # noqa: E402
from cosmoviability.space import Space       # noqa: E402

DEFAULT_DB = ROOT / "data" / "space.db"


def _space(db, level):
    with Store(db) as store:
        return Space(store.export(), level)


def cmd_queue(db, args):
    with Store(db) as store:
        print(json.dumps({"queue": store.queue_snapshot(),
                          "candidates": [{k: c[k] for k in
                                          ("slug", "name", "family", "state",
                                           "priority", "attempts", "source_arxiv_id")}
                                         for c in store.candidates()]},
                         indent=1))
    return 0


def cmd_papers(db, args):
    with Store(db) as store:
        rows = store.papers()
    print(f"{len(rows)} papers, all fetched from the live arXiv API\n")
    for p in rows:
        print(f"{p['arxiv_id']:16s} [{p['role']:16s}] {p['published'] or '?':10s} "
              f"{p['title'][:64]}")
    return 0


def cmd_dims(db, args):
    sp = _space(db, args.level)
    cov = sp.coverage()
    print(f"{args.level}: {len(sp.entities)} entities, "
          f"{len(sp.dimensions)} dimensions\n")
    print(f"{'dimension':38s} {'kind':11s} {'family':11s} {'dir':12s} "
          f"{'cov':>6s} {'n':>4s}  status")
    for d in sorted(sp.dimensions, key=lambda x: (x.kind, x.family, x.id)):
        c = cov["per_dimension"][d.id]
        if c["coverage"] < args.min_coverage:
            continue
        st = ",".join(f"{k}:{v}" for k, v in sorted(c["status"].items()))
        flag = " CONST" if c.get("constant") else ""
        print(f"{d.id:38s} {d.kind:11s} {d.family:11s} {d.direction:12s} "
              f"{c['coverage']:6.2f} {c['n']:4d}  {st}{flag}")
    return 0


def cmd_top(db, args):
    sp = _space(db, args.level)
    rep = sp.report(min_coverage=args.min_coverage, top_k=args.k)
    print(f"{args.level}: {rep['n_entities']} entities "
          f"({rep['independence']['n_independent_candidates']} independent), "
          f"{rep['n_dimensions_eligible']} eligible dims")
    print(f"sufficient for a projection claim: {rep['sufficiency']['sufficient']}")
    print(f"  {rep['sufficiency']['reason']}\n")
    if not rep["top_pairs"]:
        print("no view is rankable on this space")
        return 0
    for p in rep["top_pairs"]:
        print(f"{p['score']:>12.5g} [{p['score_basis']:9s}] {p['a']} x {p['b']}")
        print(f"{'':>14}n={p['n']} coverage={p['coverage']} |r|={p['abs_r']} "
              f"J={p['discrimination']}"
              + (f" ({p['discrimination_reason']})" if p["discrimination_reason"] else ""))
    loss = rep["best_view_information_loss"]
    if loss:
        print(f"\nbest view loses (mean residual {loss['mean_residual']}); "
              f"worst preserved:")
        for w in loss["worst_preserved"]:
            print(f"  {w['dimension']:38s} residual {w['residual']} (n={w['n']})")
    return 0


def cmd_loss(db, args):
    sp = _space(db, args.level)
    print(json.dumps(sp.information_loss(args.a, args.b), indent=1))
    return 0


def cmd_points(db, args):
    sp = _space(db, args.level)
    p = sp.project(args.a, args.b)
    print(f"view {args.a} x {args.b} @ {args.level}: {len(p['points'])} placed, "
          f"{len(p['not_placed'])} not placed\n")
    for pt in sorted(p["points"], key=lambda x: -x["a"]):
        print(f"  {pt['entity']:34s} {pt['a']:>14.6g} {pt['b']:>14.6g}  {pt['family']}")
    if p["not_placed"]:
        print("\nnot placed (with the recorded reason):")
        for m in p["not_placed"][:args.limit]:
            why = m["reason_a"] or m["reason_b"] or "no reason recorded"
            print(f"  {m['entity']:34s} {why}")
    return 0


def cmd_show(db, args):
    with Store(db) as store:
        export = store.export()
    rows, found = [], False
    for lvl in ("configuration", "candidate"):
        sp = Space(export, lvl)
        if args.entity not in sp.entities:
            continue
        found = True
        print(f"entity {args.entity}  [{lvl}]")
        for d in sp.dimensions:
            v, st, why = sp.value(args.entity, d.id)
            # cross-combination rows are expected and uninformative here: a
            # configuration simply is not the other combination
            if st == "not_applicable" and why and why.startswith("measured on combination"):
                continue
            if v is None and st == "unavailable" and not why:
                continue
            val = "—" if v is None else f"{v:.6g}"
            print(f"  {d.id:38s} {val:>14s}  {st}" + (f"  ({why})" if why else ""))
    if not found:
        print(f"no entity {args.entity!r} in either space", file=sys.stderr)
        return 1
    return 0


def cmd_check(db, args):
    """Consistency checks that would each be a silent lie if they failed."""
    checks = []

    problems = measures.validate_registry()
    checks.append(("registry self-consistent", not problems, "; ".join(problems)))

    with Store(db) as store:
        export = store.export()
        m = export["measurements"]
        bad_val = [r for r in m if (r["status"] == "measured") != (r["value"] is not None)]
        checks.append(("every 'measured' row has a value and only those do",
                       not bad_val, f"{len(bad_val)} offending rows"))
        no_reason = [r for r in m if r["status"] != "measured" and not r["reason"]]
        checks.append(("every unmeasured row carries a reason", not no_reason,
                       f"{len(no_reason)} rows without a reason"))
        unregistered = [r for r in m if r["measure_id"] not in measures.MEASURES]
        checks.append(("every stored measure is registered", not unregistered,
                       f"{len(unregistered)} unregistered"))
        orph_paper = [c for c in export["candidates"]
                      if c["source_arxiv_id"] and
                      c["source_arxiv_id"] not in {p["arxiv_id"] for p in export["papers"]}]
        checks.append(("no candidate cites a paper the API never returned",
                       not orph_paper, f"{len(orph_paper)} orphan(s)"))
        with_title = [p for p in export["papers"] if not (p["title"] or "").strip()]
        checks.append(("every stored paper has a title", not with_title,
                       f"{len(with_title)} untitled"))
        dirty = [c for c in export["candidates"]
                 if c["state"] == "queued" and c["attempts"] > 0]
        checks.append(("no candidate is 'queued' after a claim attempt",
                       not dirty, f"{len(dirty)} stuck"))

    for name, ok, detail in checks:
        print(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"  [{detail}]" if detail else ""))
    bad = [c for c in checks if not c[1]]
    if bad:
        print(f"\nRESULT: {len(bad)} CHECK(S) FAILED", file=sys.stderr)
        return 1
    print(f"\nRESULT: {len(checks)} checks pass")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=str(DEFAULT_DB))
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add_level(p):
        p.add_argument("--level", default="configuration",
                       choices=("configuration", "candidate"))
        p.add_argument("--min-coverage", type=float, default=0.5)

    sub.add_parser("queue").set_defaults(fn=cmd_queue)
    sub.add_parser("papers").set_defaults(fn=cmd_papers)
    p = sub.add_parser("dims"); add_level(p); p.set_defaults(fn=cmd_dims)
    p = sub.add_parser("top"); add_level(p)
    p.add_argument("--k", type=int, default=8); p.set_defaults(fn=cmd_top)
    p = sub.add_parser("loss"); add_level(p)
    p.add_argument("a"); p.add_argument("b"); p.set_defaults(fn=cmd_loss)
    p = sub.add_parser("points"); add_level(p)
    p.add_argument("a"); p.add_argument("b")
    p.add_argument("--limit", type=int, default=20); p.set_defaults(fn=cmd_points)
    p = sub.add_parser("show"); p.add_argument("entity"); p.set_defaults(fn=cmd_show)
    sub.add_parser("check").set_defaults(fn=cmd_check)

    args = ap.parse_args(argv)
    if not Path(args.db).exists() and args.cmd not in ("papers",):
        print(f"no store at {args.db}; run scripts/refresh_queue.py then "
              f"scripts/ingest_fitness.py", file=sys.stderr)
        return 2
    return args.fn(args.db, args)


if __name__ == "__main__":
    raise SystemExit(main())
