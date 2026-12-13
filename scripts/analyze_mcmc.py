"""Combine the MCMC chains and ask whether the error-scale gap was Gaussianisation.

The question this answers, in order:
  1. What are the *posterior* marginalised errors on w0 and wa?
  2. Did the gap to DESI (published 0.22 / 0.64) close, or survive?
  3. Are the chains converged enough for either answer to mean anything (R-1, ESS)?

If the posterior errors land near DESI's, the Hessian was simply the wrong object
(a local ellipse on a banana) and Stage 3 can quote posterior errors. If they stay
at ~half, the difference is model content (fixed ns/As/tau, compressed prior, no
lensing) and must be stated as such -- it is not fixable by sampling.

Run: .venv/Scripts/python.exe scripts/analyze_mcmc.py [--root chains/cmb_mcmc_bao]
"""

import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from cosmoviability import cmb  # noqa: E402

REPORTS = os.path.join(ROOT, "reports")
OUT_MD = os.path.join(REPORTS, "mcmc_posterior.md")
OUT_JSON = os.path.join(REPORTS, "mcmc_posterior.json")
FIGDIR = os.path.join(REPORTS, "figures")

results = []


def check(name, ok, detail=""):
    results.append({"name": name, "pass": bool(ok), "detail": detail})
    print("%-64s %s   %s" % (name, "PASS" if ok else "FAIL", detail), flush=True)


def combine_chains(chain_dir, pattern="cmb_mcmc_bao_", out_prefix="cmb_mcmc_all"):
    """Hardlink the per-process chains into one getdist-loadable set.

    Cobaya names a single-process chain '<root>.<i>.txt' (here cmb_mcmc_bao_1.1.txt),
    which getdist sees as ONE chain per root -- so a directory of six of those yields six
    unrelated single-chain roots and no cross-chain R-1. Linking them as
    '<out_prefix>_1.txt' .. '<out_prefix>_6.txt' gives getdist one set of six chains,
    which is what the Gelman-Rubin diagnostic is actually defined on.
    """
    import glob
    import shutil
    outdir = os.path.join(chain_dir, "combined")
    os.makedirs(outdir, exist_ok=True)
    files = sorted(glob.glob(os.path.join(chain_dir, pattern + "*.txt")))
    linked = []
    for i, src in enumerate(files, 1):
        dst = os.path.join(outdir, "%s_%d.txt" % (out_prefix, i))
        if os.path.exists(dst):
            os.remove(dst)
        try:
            os.link(src, dst)
        except OSError:
            shutil.copyfile(src, dst)
        linked.append(dst)
    return os.path.join(outdir, out_prefix), linked


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=None,
                    help="getdist chain root; default: combine chains/cmb_mcmc_bao_*")
    ap.add_argument("--ignore-rows", type=float, default=0.3)
    args = ap.parse_args()

    from getdist import MCSamples
    import numpy as np
    if args.root is None:
        root, linked = combine_chains(os.path.join(ROOT, "chains"))
        print("combined %d chains -> %s" % (len(linked), root), flush=True)
        args.root = root
        if len(linked) < 2:
            raise SystemExit("need at least 2 chains for a cross-chain R-1; found %d"
                             % len(linked))
    if not os.path.exists(args.root + "_1.txt") and not os.path.exists(args.root + ".txt"):
        raise SystemExit("no chains found at %s (run run_mcmc.py first)" % args.root)

    # Read the chains ourselves rather than via getdist.loadMCSamples: that reader
    # path raises AttributeError ('NoneType' has no attribute 'names') on multi-root
    # cobaya text chains (getdist 1.7.7, chain deleteFixedParams). Feeding getdist a
    # list of per-chain arrays keeps the cross-chain R-1 and avoids the reader entirely.
    import glob
    files = sorted(glob.glob(args.root + "_*.txt")) or [args.root + ".txt"]
    with open(files[0], encoding="utf-8-sig") as fh:
        header = fh.readline().lstrip("#").split()
    chains, weights = [], []
    for f in files:
        d = np.loadtxt(f, skiprows=1, ndmin=2)
        weights.append(d[:, 0])
        chains.append(d[:, 2:])          # col 0 = weight, col 1 = minuslogpost
    names = header[2:]
    samples = MCSamples(samples=chains, weights=weights, names=names,
                        settings={"ignore_rows": args.ignore_rows,
                                  "fine_bins_2D": 64},
                        label="BAO + compressed CMB, w0waCDM")
    names = [p.name for p in samples.getParamNames().names]
    print("loaded %s: %d samples, params %s"
          % (args.root, samples.samples.shape[0], names), flush=True)

    # ---- trim burn-in per chain, then compute everything numerically.
    # getdist's getConvergeTests/getMarginal need bookkeeping that multi-root cobaya
    # chains do not carry (measured: "'NoneType' object is not subscriptable"), and an
    # unexamined diagnostic is worse than none. These three functions are the whole
    # calculation, in the file, checkable by eye.
    def trim(arr, w, frac):
        k = int(frac * len(arr))
        return arr[k:], w[k:]

    trimmed = [trim(a, w, args.ignore_rows) for a, w in zip(chains, weights)]
    cols = {p.name: i for i, p in enumerate(samples.getParamNames().names)}

    def rminus1(name):
        """Gelman-Rubin: R-1 = sqrt(var_hat/W) - 1 across independent chains."""
        i = cols[name]
        means = np.array([a[:, i].mean() for a, _ in trimmed])
        variances = np.array([a[:, i].var(ddof=1) for a, _ in trimmed])
        n = min(len(a) for a, _ in trimmed)
        W = variances.mean()
        B = n * means.var(ddof=1)
        var_hat = (n - 1) / n * W + B / n
        return float(np.sqrt(var_hat / W) - 1.0)

    def wquant(vals, wts, qs):
        idx = np.argsort(vals)
        v, w = vals[idx], wts[idx]
        c = np.cumsum(w) / np.sum(w)
        return [float(np.interp(q, c, v)) for q in qs]

    allvals = {p: np.concatenate([a[:, i] for a, _ in trimmed])
               for p, i in cols.items() if p in ("H0", "ombh2", "omch2", "w", "wa")}
    allw = np.concatenate([w for _, w in trimmed])

    # Omega_m is derived from the samples, not sampled
    h = allvals["H0"] / 100.0
    allvals["omega_m"] = (allvals["ombh2"] + allvals["omch2"]) / h ** 2

    post = {}
    for p, vals in allvals.items():
        lo, med, hi = wquant(vals, allw, (0.16, 0.5, 0.84))
        post[p] = {"mean": float(np.average(vals, weights=allw)),
                   "median": med,
                   "sigma": float(np.sqrt(np.average((vals - np.average(vals, weights=allw)) ** 2,
                                                     weights=allw))),
                   "lo68": lo, "hi68": hi}

    sampled = [p for p in ("H0", "ombh2", "omch2", "w", "wa") if p in cols]
    rm1 = {p: rminus1(p) for p in sampled}
    ess = np.atleast_1d(samples.getEffectiveSamples())
    ess_max = int(np.min(ess)) if ess.size else 0

    # ---- the comparison that is the whole point
    hessian = {"w": 0.08539, "wa": 0.3092}      # reports/stage2_cmb.md, same model
    published = {"w": cmb.DESI_EQ24_W0, "wa": cmb.DESI_EQ24_WA}
    cmp_rows = []
    for p in ("w", "wa"):
        s = post[p].get("sigma")
        if s is None:
            continue
        hz, pub = hessian[p], published[p]
        cmp_rows.append({
            "param": p,
            "posterior_sigma": s,
            "hessian_sigma": hz,
            "published_sigma": pub[1],
            "posterior_vs_published": s / pub[1],
            "hessian_vs_published": hz / pub[1],
            "widening_vs_hessian": s / hz,
        })

    check("chain convergence R-1 < 0.05 for w", rm1.get("w", 9e9) < 0.05,
          "R-1=%.4f" % rm1.get("w", float("nan")))
    check("chain convergence R-1 < 0.05 for wa", rm1.get("wa", 9e9) < 0.05,
          "R-1=%.4f" % rm1.get("wa", float("nan")))
    check("effective sample size > 500 (all params)", ess_max > 500, "min ESS=%d" % ess_max)

    for row in cmp_rows:
        r = row["posterior_vs_published"]
        check("posterior sigma(%s) within a factor 2 of DESI's published" % row["param"],
              0.5 <= r <= 2.0,
              "ours %.3f vs %.2f (ratio %.2f); Hessian was %.3f (ratio %.2f)"
              % (row["posterior_sigma"], row["published_sigma"], r,
                 row["hessian_sigma"], row["hessian_vs_published"]))

    # ---- central values must still be where Stage 2 put them (sanity, not a grade)
    for p, pub in (("w", cmb.DESI_EQ24_W0), ("wa", cmb.DESI_EQ24_WA)):
        pl = (post[p]["mean"] - pub[0]) / pub[1]
        check("posterior mean %s within 1.5 sigma of DESI Eq.24" % p, abs(pl) <= 1.5,
              "%.4f vs %.4f+-%.4f (%+.2f sigma)"
              % (post[p]["mean"], pub[0], pub[1], pl))

    # ---- plot: our 2D posterior next to the published gaussian
    fig = None
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from getdist import plots
        os.makedirs(FIGDIR, exist_ok=True)
        g = plots.get_subplot_plotter(width_inch=5.2)
        g.plot_2d(samples, "w", "wa", filled=True)
        ax = g.subplots[0, 0]
        # DESI's published 1-sigma ellipse, for the eye only (independent params here)
        ax.errorbar([cmb.DESI_EQ24_W0[0]], [cmb.DESI_EQ24_WA[0]],
                    xerr=[cmb.DESI_EQ24_W0[1]], yerr=[cmb.DESI_EQ24_WA[1]],
                    fmt="o", ms=4, color="crimson", capsize=3,
                    label="DESI DR2 Eq.24 (published)")
        ax.set_title("BAO + compressed CMB: our posterior vs DESI")
        ax.legend(frameon=False, fontsize=8, loc="upper right")
        fig = os.path.join(FIGDIR, "mcmc_w0wa_vs_desi.png")
        g.export(fig)
        print("wrote %s" % fig, flush=True)
    except Exception as exc:
        print("[warn] plot failed: %s" % exc, flush=True)

    rep = {
        "root": args.root,
        "n_samples": int(samples.samples.shape[0]),
        "ignore_rows": args.ignore_rows,
        "Rminus1": rm1,
        "min_ESS": ess_max,
        "posterior": post,
        "comparison": cmp_rows,
        "figure": fig,
        "checks": results,
        "n_fail": sum(1 for r in results if not r["pass"]),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    _write_markdown(rep)
    print("\nwrote %s and %s" % (OUT_MD, OUT_JSON))
    print("RESULT: %s" % ("ALL CHECKS PASS" if rep["n_fail"] == 0 else "FAILURES PRESENT"))
    return 1 if rep["n_fail"] else 0


def _write_markdown(rep):
    L = []
    A = L.append
    A("# Posterior sampling: does the error-scale gap close?\n")
    A("**Chains:** `%s` (%d samples after discarding the first %.0f%%)\n"
      % (rep["root"], rep["n_samples"], 100 * rep["ignore_rows"]))
    A("**Same model, same likelihoods as `reports/stage2_cmb.md`** — DESI DR2 BAO + the "
      "DESI (theta*, wb, wbc) CMB prior, w0waCDM. The only change is that the posterior is "
      "now sampled (Cobaya Metropolis-Hastings, multiple chains) instead of approximated "
      "by a Hessian at the best fit.\n")
    A("## Marginals\n")
    A("| parameter | posterior mean | sigma | 68% interval |")
    A("|---|---|---|---|")
    for p, v in rep["posterior"].items():
        if "error" in v:
            A("| %s | - | - | %s |" % (p, v["error"]))
            continue
        A("| %s | %.5f | %.5f | [%.5f, %.5f] |"
          % (p, v["mean"], v["sigma"], v["lo68"], v["hi68"]))
    A("")
    A("## The gap, measured\n")
    A("| param | Hessian sigma | posterior sigma | DESI published | posterior/published | widening |")
    A("|---|---|---|---|---|---|")
    for row in rep["comparison"]:
        A("| %s | %.3f | %.3f | %.2f | %.2f | x%.2f |"
          % (row["param"], row["hessian_sigma"], row["posterior_sigma"],
             row["published_sigma"], row["posterior_vs_published"],
             row["widening_vs_hessian"]))
    A("")
    A("Reading: *widening* is how much the posterior is wider than the local Hessian "
      "ellipse. If widening alone explains the gap, the Stage 2 errors were the wrong "
      "object (a quadratic approximation of a curved posterior) and the posterior numbers "
      "are the ones to quote. Any residual factor is model content — fixed ns/As/tau, a "
      "compressed (lensing-marginalised) CMB, no perturbation sector — and sampling cannot "
      "remove it; it can only be stated.\n")
    A("## Convergence\n")
    A("- samples: **%d**; minimum effective sample size: **%d**\n"
      % (rep["n_samples"], rep["min_ESS"]))
    for p, v in rep["Rminus1"].items():
        A("- R-1 (%s) = %.4f" % (p, v))
    A("")
    if rep.get("figure"):
        A("![posterior](figures/%s)\n" % os.path.basename(rep["figure"]))
    A("## Checks\n")
    A("| # | check | status | numbers |")
    A("|---|---|---|---|")
    for i, r in enumerate(rep["checks"], 1):
        A("| M%d | %s | **%s** | %s |"
          % (i, r["name"], "PASS" if r["pass"] else "**FAIL**", r["detail"]))
    A("")
    A("**Self-checks:** %d, **failures:** %d." % (len(rep["checks"]), rep["n_fail"]))
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
