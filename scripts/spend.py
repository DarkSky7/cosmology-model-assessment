#!/usr/bin/env python3
"""spend.py — what did Hermes actually cost, at DeepSeek's published rates?

WHY THIS EXISTS
    Mike wants the projected DeepSeek spend for each stage of a tool's evolution.
    Projections are only credible if they are anchored to measured usage, and Hermes
    already records per-session token counts in `state.db` but leaves the cost columns
    empty (`cost_source = none`). This computes the money from those counts.

RATES (USD per 1M tokens; https://api-docs.deepseek.com/quick_start/pricing,
read 2026-12-08, deepseek-flash):
    input cache hit  off-peak 0.003   peak 0.006
    input cache miss off-peak 0.15    peak 0.30
    output           off-peak 0.60    peak 1.20
    Peak = 01:00-04:00 and 06:00-10:00 UTC, Mon-Fri, excluding Chinese public
    holidays; every other hour is half price. deepseek-v4-pro is separately expensive
    (~4x flash on input, ~3.3x on output) and is NOT priced here — pass --model pro.

USAGE
    python scripts/spend.py                  # last 10 sessions + totals
    python scripts/spend.py --days 2         # window
    python scripts/spend.py --all            # every session on record
    python scripts/spend.py --json           # machine-readable

CAVEAT that matters: a session's tokens are attributed to the hour the session
STARTED, so a long session spanning a window boundary is priced wholly at one rate.
Treat the totals as ±20% and the per-turn figure as the useful number.
"""
import argparse
import datetime as dt
import json
import os
import sqlite3
import sys

DB = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")),
                  "hermes", "profiles", "msi", "state.db")

RATES_FLASH = {"hit": 0.003, "miss": 0.15, "out": 0.60}      # off-peak, per 1M
RATES_PRO = {"hit": 0.022, "miss": 0.66, "out": 1.98}
PEAK_WINDOWS_UTC = ((1, 4), (6, 10))


def is_peak(ts):
    when = dt.datetime.fromtimestamp(ts, dt.timezone.utc)
    if when.weekday() > 4:
        return False
    return any(a <= when.hour < b for a, b in PEAK_WINDOWS_UTC)


def cost(inp, out, hit, peak, rates):
    mult = 2.0 if peak else 1.0
    return (hit * rates["hit"] + inp * rates["miss"] + out * rates["out"]) / 1e6 * mult


def load(days=None, use_all=False):
    if not os.path.exists(DB):
        sys.exit("no session db at %s" % DB)
    con = sqlite3.connect(DB)
    con.row_factory = sqlite3.Row
    sql = ("select id,title,model,started_at,message_count,api_call_count,input_tokens,"
           "output_tokens,cache_read_tokens,cache_write_tokens,estimated_cost_usd,"
           "actual_cost_usd from sessions order by started_at desc")
    rows = list(con.execute(sql))
    if not use_all:
        cutoff = (dt.datetime.now() - dt.timedelta(days=days or 10)).timestamp()
        rows = [r for r in rows if (r["started_at"] or 0) >= cutoff]
    return rows


def summarise(rows, rates, model_filter=None):
    out = []
    for r in rows:
        inp = r["input_tokens"] or 0
        outt = r["output_tokens"] or 0
        hit = r["cache_read_tokens"] or 0
        peak = is_peak(r["started_at"] or 0)
        out.append({
            "started": dt.datetime.fromtimestamp(r["started_at"] or 0).strftime("%Y-%m-%d %a %H:%M"),
            "title": (r["title"] or "")[:38],
            "model": r["model"],
            "msgs": r["message_count"], "calls": r["api_call_count"],
            "in": inp, "out": outt, "hit": hit,
            "peak": peak,
            "usd": round(cost(inp, outt, hit, peak, rates), 4),
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--days", type=int, default=10)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--model", choices=("flash", "pro"), default="flash")
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args()

    rates = RATES_FLASH if a.model == "flash" else RATES_PRO
    rows = summarise(load(a.days, a.all), rates)
    total = sum(r["usd"] for r in rows)
    peak_usd = sum(r["usd"] for r in rows if r["peak"])
    tok_in = sum(r["in"] for r in rows)
    tok_out = sum(r["out"] for r in rows)
    tok_hit = sum(r["hit"] for r in rows)

    if a.json:
        print(json.dumps({"model": a.model, "sessions": rows, "total_usd": round(total, 4),
                          "peak_usd": round(peak_usd, 4),
                          "extra_from_peak_usd": round(peak_usd / 2, 4)}, indent=2))
        return 0

    print("%-17s %-38s %5s %6s %10s %9s %7s %6s" %
          ("started", "title", "msgs", "calls", "input", "output", "peak?", "USD"))
    for r in rows:
        print("%-17s %-38s %5s %6s %10s %9s %7s %6.4f" %
              (r["started"], r["title"], r["msgs"], r["calls"], r["in"], r["out"],
               "PEAK" if r["peak"] else "-", r["usd"]))
    print("\n%d sessions   in=%s  out=%s  cache_read=%s" % (len(rows), tok_in, tok_out, tok_hit))
    print("total $%.4f   of which peak-priced $%.4f (peak premium wasted: $%.4f)"
          % (total, peak_usd, peak_usd / 2))
    print("rates: %s off-peak (hit/miss/out per 1M = %.3f/%.2f/%.2f), peak = 2x"
          % (a.model, rates["hit"], rates["miss"], rates["out"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
