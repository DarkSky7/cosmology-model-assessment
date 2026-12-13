"""Posterior sampling for the BAO+CMB row -- closing the error-scale gap.

Why this exists: on DESI DR2 BAO + the DESI (theta*,wb,wbc) CMB prior the Hessian
ellipse gives sigma(w) = 0.085 and sigma(wa) = 0.309, while DESI publish 0.22 and
0.64. Two explanations, and only sampling separates them:

  (a) Gaussianisation -- a Hessian at the best fit is not the marginal of a curved
      (banana) posterior, so the local ellipse is too tight. Sampling fixes this.
  (b) Model choice -- fixed ns/As/tau, no CMB lensing, compressed prior. Sampling
      does NOT fix this; if the gap survives MCMC it is this.

So this script samples the *same* model with the *same* likelihoods and reports
the posterior marginalised errors next to the Hessian numbers. It is a
measurement of the gap's cause, not a cosmetic re-quote.

One process per chain (no MPI on Windows). Run several with different --chain and
different seeds, then scripts/analyze_mcmc.py combines them and computes R-1.

Run: .venv/Scripts/python.exe scripts/run_mcmc.py --chain 1 --samples 8000
"""

import argparse
import logging
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import run_fit as RF  # noqa: E402

FREE = ["H0", "omch2", "ombh2", "w", "wa"]
OUTDIR = os.path.join(ROOT, "chains")


def best_fit(dataset="bao_cmb_eu"):
    """Best fit + Hessian sigmas from the Stage 2 report, used as ref/proposal.

    Without this the chain starts at H0=68, w=-1, wa=0 with default proposal widths,
    rejects everything and dies with 'chain stuck for 200 attempts' (measured). The
    proposal width that matters is the CONDITIONAL posterior width, which for a banana
    is much smaller than the marginal one -- hence per-parameter proposals from the
    covariance rather than the defaults.
    """
    import json
    path = os.path.join(ROOT, "reports", "stage2_cmb.json")
    try:
        rep = json.load(open(path, encoding="utf-8"))
        f = rep["fits"]["%s|w0wa" % dataset]
        return ({p: f["params"][p]["value"] for p in FREE},
                {p: (f["params"][p]["sigma"] or 0.05) for p in FREE})
    except Exception as exc:
        print("[warn] could not read %s (%s); falling back to START" % (path, exc))
        return ({p: RF.START[p] for p in FREE}, {p: 0.05 for p in FREE})


def write_covmat(dataset="bao_cmb_eu"):
    """Compute the local Hessian covariance at the best fit and write a CosmoMC .covmat.

    Deliberately NOT taken from reports/stage2_cmb.json: that fit refuses to quote a
    sigma for H0 (its principal axis comes back non-quadratic, which is a *reporting*
    decision), so the stored covariance is incomplete. Here we only need a proposal
    geometry, so a fresh numerical Hessian at the reference point is both cheaper and
    more honest -- it is allowed to be an approximation of the proposal, not a claim
    about the posterior.

    A diagonal proposal on this strongly correlated surface accepted only 4-9% of
    steps (~11-25 likelihood calls per accepted sample); the full covariance fixes it.
    """
    import numpy as np
    ref, _ = best_fit(dataset)
    out = os.path.join(OUTDIR, "cmb_mcmc_%s.covmat" % dataset.split("_")[0])
    try:
        model, _ = RF.build(FREE, like_block_for(dataset), ppf=True)
        obj = RF.Objective(model, FREE)
        theta = np.array([ref[p] for p in FREE], dtype=float)
        cov = None
        for h_rel in (2e-3, 5e-4, 2e-4):
            H = RF.hessian(obj.chi2, theta, h_rel=h_rel)
            try:
                c = 2.0 * np.linalg.inv(H)
                if np.all(np.isfinite(c)) and np.all(np.linalg.eigvalsh(c) > 0):
                    cov = c
                    break
            except np.linalg.LinAlgError:
                continue
        if cov is None:
            raise RuntimeError("no positive-definite covariance at ref")
        os.makedirs(OUTDIR, exist_ok=True)
        # Cobaya's own covmat format: one "#"-prefixed header line of parameter names,
        # then a plain numeric square matrix (NOT the CosmoMC named-triplet format).
        with open(out, "w", encoding="utf-8") as fh:
            fh.write("# " + " ".join(FREE) + "\n")
            for i in range(len(FREE)):
                fh.write(" ".join("%.10g" % cov[i, j] for j in range(len(FREE))) + "\n")
        print("[chain] proposal covmat from a fresh Hessian -> %s" % out, flush=True)
        return out
    except Exception as exc:
        print("[warn] no covmat (%s); expect a slow diagonal chain" % exc)
        return None


def like_block_for(dataset):
    if dataset == "bao_cmb_eu":
        return {"bao.desi_dr2": None, "cosmoviability.cmb.DESIEarlyUniverseCMB": None}
    if dataset == "pp_bao_cmb_eu":
        return {"sn.pantheonplus": {"use_abs_mag": False},
                "bao.desi_dr2": None, "cosmoviability.cmb.DESIEarlyUniverseCMB": None}
    raise SystemExit("unknown dataset %r" % dataset)


def build_info(chain, samples, burn_in, seed, dataset="bao_cmb_eu"):
    ref, prop = best_fit(dataset)
    params = dict(RF.FIXED)
    for name in FREE:
        lo, hi = RF.BOUNDS[name]
        params[name] = {"prior": {"min": lo, "max": hi},
                        "ref": ref[name],
                        "proposal": prop[name]}
    covmat = write_covmat(dataset)
    like = like_block_for(dataset)

    return {
        "output": os.path.join(OUTDIR, "cmb_mcmc_%s_%d" % (dataset.split("_")[0], chain)),
        "packages_path": RF.PACKAGES,
        "debug": False,
        "theory": {"camb": {"extra_args": {"num_massive_neutrinos": 1,
                                          "dark_energy_model": "ppf"}}},
        "likelihood": like,
        "params": params,
        "sampler": {"mcmc": {
            "burn_in": burn_in,
            "max_samples": samples,
            # learn the proposal from the run's own covariance: with a banana this
            # matters more than any of the numerical settings
            "learn_proposal": True,
            "learn_proposal_Rminus1_max": 50.0,
            "Rminus1_stop": 0.004,
            "Rminus1_cl_stop": 0.02,
            "seed": seed,
            "oversample_power": 0.4,
            "drag": False,
            **({"covmat": covmat} if covmat else {}),
        }},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chain", type=int, default=1)
    ap.add_argument("--samples", type=int, default=8000)
    ap.add_argument("--burn-in", type=int, default=1500)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--dataset", default="bao_cmb_eu")
    args = ap.parse_args()

    logging.getLogger("cobaya").setLevel(logging.WARNING)
    os.makedirs(OUTDIR, exist_ok=True)
    seed = args.seed if args.seed is not None else 1000 + args.chain
    info = build_info(args.chain, args.samples, args.burn_in, seed, args.dataset)

    from cobaya.run import run
    print("[chain %d] dataset=%s seed=%d samples=%d -> %s"
          % (args.chain, args.dataset, seed, args.samples, info["output"]), flush=True)
    run(info)
    print("[chain %d] done" % args.chain, flush=True)


if __name__ == "__main__":
    main()
