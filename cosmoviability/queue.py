"""SQLite-backed evaluation queue and measurement store.

The database is a *working* store: `data/space.db` is git-ignored and
regenerable from (a) the arXiv metadata fetch and (b) the committed reports under
``reports/``.  The artifact of record is the JSON export
(``reports/space/space.json``), which IS tracked -- same split this repo already
uses for ``chains/`` (regenerable, ignored) versus ``reports/*.md`` (tracked).

Why SQLite and not an experiment-tracking platform (see docs/SPACE.md for the
survey): MLflow's data model is "numeric metric that goes up over time".  Half of
what we must store is not a number -- ``refused``, ``not_applicable``,
``UNMENTIONED`` with a reason attached -- and the rest are dimensions with no
merit ordering.  Flattening that into a float column is how the refusal layer
would quietly die: an absent measurement and a zero measurement would become the
same thing.

Concurrency: the queue is a single-writer store (SQLite WAL).  Claims are
timestamped so a worker that dies mid-evaluation does not strand a candidate
forever -- ``reclaim_stale()`` returns it to ``queued``.
"""

from __future__ import annotations

import json
import sqlite3
import datetime as _dt
from pathlib import Path

from . import measures

SCHEMA_VERSION = 1

# --------------------------------------------------------------------------
# Queue vocabulary.  A candidate is a *model specification*, not a paper: one
# paper can propose several candidates, and a paper can be pure input (a data
# release or a prior derivation) with no candidate of its own.  Keeping those
# apart is why `papers` and `candidates` are separate tables.
# --------------------------------------------------------------------------
QUEUE_STATES = (
    "queued",      # in the queue, nobody working on it
    "claimed",     # a worker has taken it
    "evaluated",   # at least one combination produced measurements
    "refused",     # evaluated, and the harness refuses a verdict (reason recorded)
    "deferred",    # cannot be evaluated with the present pipeline; reason recorded
)
PAPER_ROLES = (
    "candidate_source",  # proposes a model to evaluate
    "data",              # a data release
    "prior",             # derives/compresses a likelihood or prior we consume
    "method",            # an estimator, sampler or diagnostic we use
    "anchor",            # published numbers we gate against
)

_SCHEMA = f"""
PRAGMA journal_mode=WAL;

CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT NOT NULL
);

-- arXiv metadata, exactly as the API returned it.  Never hand-written.
CREATE TABLE IF NOT EXISTS papers (
    arxiv_id         TEXT PRIMARY KEY,
    version          TEXT,
    title            TEXT NOT NULL,
    abstract         TEXT,
    authors          TEXT,
    published        TEXT,
    updated          TEXT,
    primary_category TEXT,
    journal_ref      TEXT,
    doi              TEXT,
    role             TEXT NOT NULL,
    fetched_utc      TEXT NOT NULL,
    CHECK (role IN ({','.join(repr(r) for r in PAPER_ROLES)}))
);

CREATE TABLE IF NOT EXISTS candidates (
    id                    INTEGER PRIMARY KEY,
    slug                  TEXT NOT NULL UNIQUE,
    name                  TEXT NOT NULL,
    source_arxiv_id       TEXT REFERENCES papers(arxiv_id),
    family                TEXT,
    n_free_params         INTEGER,
    declares_perturbations INTEGER,
    is_nested_in_lcdm     INTEGER,
    notes                 TEXT,
    created_utc           TEXT NOT NULL
);

CREATE TABLE IF NOT EXISTS queue (
    candidate_id INTEGER PRIMARY KEY REFERENCES candidates(id),
    state        TEXT NOT NULL CHECK (state IN ({','.join(repr(s) for s in QUEUE_STATES)})),
    priority     INTEGER NOT NULL DEFAULT 0,
    claimed_by   TEXT,
    claimed_utc  TEXT,
    attempts     INTEGER NOT NULL DEFAULT 0,
    last_error   TEXT,
    updated_utc  TEXT NOT NULL
);

-- Provenance of one (candidate, combination) evaluation attempt.
CREATE TABLE IF NOT EXISTS evaluation_runs (
    id           INTEGER PRIMARY KEY,
    candidate_id INTEGER NOT NULL REFERENCES candidates(id),
    combo        TEXT NOT NULL,
    script       TEXT,
    started_utc  TEXT,
    finished_utc TEXT,
    outcome      TEXT,
    note         TEXT
);

-- THE SPACE.  One row per (candidate, combination, measure).  Status is part of
-- the row: a dimension that exists but was not measured is stored with its
-- reason, never as a missing row and never as 0.
CREATE TABLE IF NOT EXISTS measurements (
    candidate_id INTEGER NOT NULL REFERENCES candidates(id),
    combo        TEXT NOT NULL DEFAULT '',
    measure_id   TEXT NOT NULL,
    value        REAL,
    status       TEXT NOT NULL CHECK (status IN ({','.join(repr(s) for s in measures.MEASUREMENT_STATUSES)})),
    reason       TEXT,
    source       TEXT,
    recorded_utc TEXT NOT NULL,
    PRIMARY KEY (candidate_id, combo, measure_id),
    CHECK ( (status = 'measured') = (value IS NOT NULL) )
);

CREATE TABLE IF NOT EXISTS criterion_profiles (
    candidate_id  INTEGER NOT NULL REFERENCES candidates(id),
    criterion_id  TEXT NOT NULL,
    status        TEXT NOT NULL,
    evidence      TEXT,
    recorded_utc  TEXT NOT NULL,
    PRIMARY KEY (candidate_id, criterion_id)
);

CREATE TABLE IF NOT EXISTS refusals_log (
    id           INTEGER PRIMARY KEY,
    candidate_id INTEGER NOT NULL REFERENCES candidates(id),
    combo        TEXT NOT NULL DEFAULT '',
    refusal_key  TEXT NOT NULL,
    reason       TEXT,
    recorded_utc TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_meas_candidate ON measurements(candidate_id);
CREATE INDEX IF NOT EXISTS idx_meas_measure   ON measurements(measure_id);
CREATE INDEX IF NOT EXISTS idx_queue_state    ON queue(state, priority DESC);
"""


def utcnow() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


class Store:
    """Thin, explicit wrapper. Every mutation is a transaction; no hidden state."""

    def __init__(self, path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.path, isolation_level=None)
        self.db.row_factory = sqlite3.Row
        self.db.execute("PRAGMA foreign_keys=ON")
        self.db.executescript(_SCHEMA)
        self.db.execute(
            "INSERT INTO meta(key,value) VALUES('schema_version',?) "
            "ON CONFLICT(key) DO UPDATE SET value=excluded.value",
            (str(SCHEMA_VERSION),))

    def close(self):
        self.db.close()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    # -- papers ----------------------------------------------------------
    def upsert_paper(self, *, arxiv_id, title, role, version=None, abstract=None,
                     authors=None, published=None, updated=None,
                     primary_category=None, journal_ref=None, doi=None):
        assert role in PAPER_ROLES, f"bad paper role {role!r}"
        if not title or not title.strip():
            raise ValueError(f"{arxiv_id}: refusing to store a paper with no title")
        self.db.execute(
            """INSERT INTO papers(arxiv_id,version,title,abstract,authors,published,
                                  updated,primary_category,journal_ref,doi,role,fetched_utc)
               VALUES(?,?,?,?,?,?,?,?,?,?,?,?)
               ON CONFLICT(arxiv_id) DO UPDATE SET
                 version=excluded.version, title=excluded.title,
                 abstract=excluded.abstract, authors=excluded.authors,
                 published=excluded.published, updated=excluded.updated,
                 primary_category=excluded.primary_category,
                 journal_ref=excluded.journal_ref, doi=excluded.doi,
                 role=excluded.role, fetched_utc=excluded.fetched_utc""",
            (arxiv_id, version, title.strip(), abstract, authors, published, updated,
             primary_category, journal_ref, doi, role, utcnow()))

    # -- candidates ------------------------------------------------------
    def add_candidate(self, *, slug, name, source_arxiv_id=None, family=None,
                      n_free_params=None, declares_perturbations=None,
                      is_nested_in_lcdm=None, notes=None, priority=0):
        if source_arxiv_id is not None:
            row = self.db.execute("SELECT 1 FROM papers WHERE arxiv_id=?",
                                  (source_arxiv_id,)).fetchone()
            if row is None:
                # The anti-fabrication gate: a candidate cannot cite a paper
                # that the arXiv API has not actually returned to us.
                raise ValueError(f"{slug}: source paper {source_arxiv_id} is not in "
                                 f"the papers table; refresh the queue first")
        self.db.execute(
            """INSERT INTO candidates(slug,name,source_arxiv_id,family,n_free_params,
                   declares_perturbations,is_nested_in_lcdm,notes,created_utc)
               VALUES(?,?,?,?,?,?,?,?,?)
               ON CONFLICT(slug) DO UPDATE SET
                 name=excluded.name, source_arxiv_id=excluded.source_arxiv_id,
                 family=excluded.family, n_free_params=excluded.n_free_params,
                 declares_perturbations=excluded.declares_perturbations,
                 is_nested_in_lcdm=excluded.is_nested_in_lcdm, notes=excluded.notes""",
            (slug, name, source_arxiv_id, family, n_free_params,
             None if declares_perturbations is None else int(bool(declares_perturbations)),
             None if is_nested_in_lcdm is None else int(bool(is_nested_in_lcdm)),
             notes, utcnow()))
        cid = self.candidate_id(slug)
        self.db.execute(
            """INSERT INTO queue(candidate_id,state,priority,updated_utc)
               VALUES(?, 'queued', ?, ?)
               ON CONFLICT(candidate_id) DO UPDATE SET priority=excluded.priority""",
            (cid, priority, utcnow()))
        return cid

    def candidate_id(self, slug) -> int:
        row = self.db.execute("SELECT id FROM candidates WHERE slug=?", (slug,)).fetchone()
        if row is None:
            raise KeyError(f"no candidate {slug!r}")
        return row["id"]

    # -- queue state machine --------------------------------------------
    def claim(self, worker, limit=1):
        """Atomically move up to `limit` queued candidates to `claimed`."""
        out = []
        for _ in range(limit):
            row = self.db.execute(
                "SELECT candidate_id FROM queue WHERE state='queued' "
                "ORDER BY priority DESC, candidate_id ASC LIMIT 1").fetchone()
            if row is None:
                break
            cid = row["candidate_id"]
            self.db.execute(
                """UPDATE queue SET state='claimed', claimed_by=?, claimed_utc=?,
                          attempts=attempts+1, updated_utc=?
                   WHERE candidate_id=? AND state='queued'""",
                (worker, utcnow(), utcnow(), cid))
            out.append(cid)
        return out

    def set_state(self, candidate_id, state, *, error=None):
        assert state in QUEUE_STATES, f"bad state {state!r}"
        cur = self.db.execute(
            """UPDATE queue SET state=?, last_error=?, updated_utc=?
               WHERE candidate_id=?""",
            (state, error, utcnow(), candidate_id))
        if cur.rowcount == 0:
            raise KeyError(f"candidate {candidate_id} is not in the queue")

    def reclaim_stale(self, older_than_minutes=180):
        """Return claims abandoned by a dead worker to `queued`.

        Without this a crashed evaluation strands its candidate permanently, which
        is the queue equivalent of a silently missing measurement.
        """
        cutoff = (_dt.datetime.now(_dt.timezone.utc)
                  - _dt.timedelta(minutes=older_than_minutes)).strftime("%Y-%m-%dT%H:%M:%SZ")
        cur = self.db.execute(
            """UPDATE queue SET state='queued', claimed_by=NULL, claimed_utc=NULL,
                      updated_utc=?, last_error='reclaimed: claim went stale'
               WHERE state='claimed' AND claimed_utc IS NOT NULL AND claimed_utc < ?""",
            (utcnow(), cutoff))
        return cur.rowcount

    def queue_snapshot(self):
        return [dict(r) for r in self.db.execute(
            """SELECT q.state, COUNT(*) n FROM queue q GROUP BY q.state
               ORDER BY q.state""").fetchall()]

    # -- measurements ----------------------------------------------------
    def record_measure(self, candidate_id, measure_id, value=None, *, combo="",
                       status="measured", reason=None, source=None):
        measures.get(measure_id)          # raises on an unregistered id
        assert status in measures.MEASUREMENT_STATUSES, f"bad status {status!r}"
        if status == "measured":
            if value is None:
                raise ValueError(f"{measure_id}: status 'measured' with no value")
            value = float(value)
        else:
            value = None
            if not reason:
                raise ValueError(
                    f"{measure_id}: a non-measured dimension needs a reason "
                    f"(status={status!r}); silent absence is not allowed")
        self.db.execute(
            """INSERT INTO measurements(candidate_id,combo,measure_id,value,status,
                                        reason,source,recorded_utc)
               VALUES(?,?,?,?,?,?,?,?)
               ON CONFLICT(candidate_id,combo,measure_id) DO UPDATE SET
                 value=excluded.value, status=excluded.status, reason=excluded.reason,
                 source=excluded.source, recorded_utc=excluded.recorded_utc""",
            (candidate_id, combo or "", measure_id, value, status, reason, source, utcnow()))

    def log_refusal(self, candidate_id, refusal_key, reason, combo=""):
        self.db.execute(
            """INSERT INTO refusals_log(candidate_id,combo,refusal_key,reason,recorded_utc)
               VALUES(?,?,?,?,?)""",
            (candidate_id, combo or "", refusal_key, reason, utcnow()))

    def set_criterion(self, candidate_id, criterion_id, status, evidence=None):
        self.db.execute(
            """INSERT INTO criterion_profiles(candidate_id,criterion_id,status,evidence,recorded_utc)
               VALUES(?,?,?,?,?)
               ON CONFLICT(candidate_id,criterion_id) DO UPDATE SET
                 status=excluded.status, evidence=excluded.evidence,
                 recorded_utc=excluded.recorded_utc""",
            (candidate_id, criterion_id, status, evidence, utcnow()))

    # -- reads -----------------------------------------------------------
    def candidates(self):
        return [dict(r) for r in self.db.execute(
            """SELECT c.*, q.state, q.priority, q.attempts
               FROM candidates c JOIN queue q ON q.candidate_id=c.id
               ORDER BY c.id""").fetchall()]

    def papers(self):
        return [dict(r) for r in self.db.execute(
            "SELECT * FROM papers ORDER BY published DESC").fetchall()]

    def measurements(self):
        return [dict(r) for r in self.db.execute(
            "SELECT * FROM measurements ORDER BY candidate_id, measure_id, combo").fetchall()]

    def criterion_profiles(self):
        return [dict(r) for r in self.db.execute(
            "SELECT * FROM criterion_profiles ORDER BY candidate_id, criterion_id").fetchall()]

    def refusals(self):
        return [dict(r) for r in self.db.execute(
            "SELECT * FROM refusals_log ORDER BY candidate_id, refusal_key").fetchall()]

    # -- export ----------------------------------------------------------
    def export(self):
        return {
            "schema_version": SCHEMA_VERSION,
            "exported_utc": utcnow(),
            "registry": measures.registry_document(),
            "papers": self.papers(),
            "candidates": self.candidates(),
            "queue": self.queue_snapshot(),
            "measurements": self.measurements(),
            "criterion_profiles": self.criterion_profiles(),
            "refusals": self.refusals(),
        }

    def export_to(self, path):
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(self.export(), indent=1, sort_keys=True), encoding="utf-8")
        return p


if __name__ == "__main__":
    problems = measures.validate_registry()
    if problems:
        raise SystemExit("registry invalid: " + "; ".join(problems))
    import tempfile, os
    with tempfile.TemporaryDirectory() as td:
        with Store(Path(td) / "t.db") as s:
            print("schema OK, states:", s.queue_snapshot())
            print("tables:", [r[0] for r in s.db.execute(
                "SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")])
