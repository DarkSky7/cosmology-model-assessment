"""Refresh the evaluation queue from the live arXiv API.

Two gates, both deliberate:

**Verification gate.** Every seeded ID must come back with ``expect`` present in
its title, or it is refused and the mismatch is printed.  This exists because
during this build two IDs recalled from memory were wrong (2411.06000 was SPT-3G
lensing, not the CMB-compression paper; gr-qc/0101002 was a quantum-gravity paper,
not Chevallier-Polarski).  A fabricated ID is indistinguishable from a real one in
a citation, so the harness must be structurally unable to store one.

**Role gate.** A paper is not a model.  ``data``/``prior``/``method``/``anchor``
papers are inputs to the harness; only ``candidate_source`` papers spawn
candidates.  Conflating them is how an evaluation queue fills up with things that
were never candidates.

Discovery results are stored as fetched, with ``fetched_utc``, so the queue is
reproducible in the sense that matters: you can see exactly what the API returned
on a given day.  Discovery is *not* pinned -- a later run may find newer papers,
which is the point of a queue.

Usage:
  python scripts/refresh_queue.py                  # seeds + discovery
  python scripts/refresh_queue.py --no-discovery   # seeds only (offline-ish)
  python scripts/refresh_queue.py --db <path>
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from cosmoviability.queue import Store, QUEUE_STATES   # noqa: E402

SEEDS = ROOT / "data" / "queue-seeds.json"
DEFAULT_DB = ROOT / "data" / "space.db"


def _client():
    import arxiv
    return arxiv, arxiv.Client(page_size=50, delay_seconds=3, num_retries=3)


def _meta(a):
    return {
        "arxiv_id": a.get_short_id().split("v")[0],
        "version": a.get_short_id().split("v")[-1] if "v" in a.get_short_id() else None,
        "title": " ".join(a.title.split()),
        "abstract": " ".join((a.summary or "").split()),
        "authors": ", ".join(x.name for x in a.authors),
        "published": a.published.strftime("%Y-%m-%d") if a.published else None,
        "updated": a.updated.strftime("%Y-%m-%d") if a.updated else None,
        "primary_category": getattr(a, "primary_category", None),
        "journal_ref": getattr(a, "journal_ref", None),
        "doi": getattr(a, "doi", None),
    }


def fetch_seeds(store, seeds, *, verbose=True):
    arxiv, client = _client()
    wanted = {p["arxiv_id"]: p for p in seeds["papers"]}
    got, refused = {}, []
    for a in client.results(arxiv.Search(id_list=list(wanted))):
        m = _meta(a)
        got[m["arxiv_id"]] = m

    for aid, spec in wanted.items():
        m = got.get(aid)
        if m is None:
            refused.append({"arxiv_id": aid, "reason": "not returned by the arXiv API"})
            continue
        if spec["expect"].lower() not in m["title"].lower():
            refused.append({
                "arxiv_id": aid,
                "reason": f"title mismatch: expected {spec['expect']!r} in "
                          f"{m['title'][:90]!r}",
                "expected": spec["expect"], "actual": m["title"]})
            continue
        store.upsert_paper(role=spec["role"], **m)
        if verbose:
            print(f"  OK   {aid:14s} [{spec['role']:16s}] {m['title'][:60]}")
    for r in refused:
        print(f"  REFUSED {r['arxiv_id']}: {r['reason']}", file=sys.stderr)
    return refused


def fetch_discovery(store, seeds, *, verbose=True):
    arxiv, client = _client()
    seen = set()
    found = []
    existing_role = {p["arxiv_id"]: p["role"] for p in store.papers()}
    for spec in seeds.get("discovery", []):
        if verbose:
            print(f"  query: {spec['query']}")
        search = arxiv.Search(query=spec["query"], max_results=spec["max_results"],
                              sort_by=arxiv.SortCriterion.Relevance)
        for a in client.results(search):
            m = _meta(a)
            if m["arxiv_id"] in seen:
                continue
            seen.add(m["arxiv_id"])
            # A paper already enqueued in a deliberate role (anchor/data/prior/
            # method) is NOT reclassified by a keyword search that happens to
            # match it.  Measured bug: DESI DR2 II was stored as 'anchor', then a
            # discovery query overwrote it to 'candidate_source' and it reappeared
            # as a candidate model with family 'neutrino'.
            prior_role = existing_role.get(m["arxiv_id"])
            if prior_role is not None and prior_role != spec["role"]:
                if verbose:
                    print(f"    ~ {m['arxiv_id']:14s} kept role={prior_role} "
                          f"(discovery wanted {spec['role']})")
                continue
            store.upsert_paper(role=spec["role"], **m)
            found.append({**m, "role": spec["role"],
                          "family_keywords": spec.get("family_keywords", {})})
            if verbose:
                print(f"    + {m['arxiv_id']:14s} {m['title'][:64]}")
    return found


def classify_family(title, abstract, table):
    """Declared keyword rule; records which keyword fired. Not a model's opinion."""
    blob = f"{title} {abstract}".lower()
    for family in sorted(table):
        kw = table[family].lower()
        if kw in blob:
            return family, kw
    return "unclassified", None


def seed_candidates(store, seeds, discovered, *, verbose=True):
    for c in seeds["candidates"]:
        store.add_candidate(**c)
        if verbose:
            print(f"  candidate {c['slug']:22s} family={c['family']}")

    for m in discovered:
        slug = m["arxiv_id"].replace("/", "-")
        family, kw = classify_family(m["title"], m["abstract"] or "",
                                     m["family_keywords"])
        note = (f"discovered from arXiv {m['arxiv_id']}; family assigned by keyword "
                f"rule {'%r' % kw if kw else '(no keyword matched)'}. FAMILY IS A "
                f"KEYWORD HEURISTIC, NOT A READING: it must be reviewed by a human "
                f"before it is used to stratify anything, and the configuration "
                f"space therefore classes by MODEL rather than by family. No "
                f"implementation exists in this pipeline, so the candidate is "
                f"expected to be 'deferred' after the first evaluation attempt.")
        store.add_candidate(slug=slug, name=m["title"][:200],
                            source_arxiv_id=m["arxiv_id"], family=family,
                            notes=note, priority=-1)
        if verbose:
            print(f"  candidate {slug:22s} family={family}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default=str(DEFAULT_DB))
    ap.add_argument("--no-discovery", action="store_true")
    ap.add_argument("--seeds", default=str(SEEDS))
    args = ap.parse_args(argv)

    seeds = json.loads(Path(args.seeds).read_text(encoding="utf-8"))
    print(f"arXiv seed verification ({len(seeds['papers'])} seeded papers)")
    with Store(args.db) as store:
        refused = fetch_seeds(store, seeds)
        discovered = [] if args.no_discovery else fetch_discovery(store, seeds)
        print(f"\nCandidates ({len(seeds['candidates'])} declared + "
              f"{len(discovered)} discovered)")
        seed_candidates(store, seeds, discovered)

        snap = store.queue_snapshot()
        n_papers = len(store.papers())
        n_cand = len(store.candidates())
    print(f"\npapers: {n_papers}   candidates: {n_cand}   queue: {snap}")
    if refused:
        print(f"\n{len(refused)} seed(s) refused -- see stderr above. Refusals are the "
              f"gate working, not a failure.", file=sys.stderr)
        return 1
    print("RESULT: queue refreshed, every seed verified against the live API")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
