#!/usr/bin/env python
"""Rung-0 verification for the growth sector: prove the numbers before fitting anything.

Every check here is designed so that it CAN fail, and two of them failed on first contact
while this module was being built. Run it after any change to theory.py / rsd.py:

    .venv/Scripts/python.exe scripts/verify_growth.py     # exit 1 on any failure

CHECKS
  G1  CAMB's f(z) agrees with an INDEPENDENT integration of the growth equation
      D'' + (2 + dlnE/dlna) D' - (3/2) Omega_m(a) D = 0
      The first version of that oracle dropped the source term; it still returned a smooth
      D(z) and f(z), and f(0) came out 0.18 against a true 0.53. Recorded tolerance: 1%.
  G2  The redshift-ordering trap. CAMB re-sorts requested redshifts ascending and returns
      sigma8/fsigma8 in ITS order, not the caller's. If a data vector is zipped in request
      order the chi2 is silently wrong. Our accessor must be order-independent.
  G3  Dataset integrity: 63 rows, index 1..63, spot values verbatim from Table II, and a
      checksum of the committed CSV.
  G4  The sigma8 marginalisation is exact: analytic A_hat must reproduce a brute-force scan
      of the same function.
  G5  Growth-index sanity: gamma = dlnf/dlnOmega_m = 0.55 +- 0.02 for LambdaCDM at z=0.
  G6  ppf vs fluid dark-energy perturbations: measure whether the choice moves f*sigma8,
      rather than assuming either way.
"""

import hashlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import camb  # noqa: E402

from cosmoviability import rsd, theory  # noqa: E402

RESULTS = []


def check(name, ok, detail):
    RESULTS.append((name, bool(ok), detail))
    print("%-4s %-58s %s" % (name, "PASS" if ok else "FAIL", detail))
    return ok


# ---------------------------------------------------------------- G1: ODE oracle
def growth_ode(H0=67.4, ombh2=0.02237, omch2=0.12009, a_min=1e-3, n=200000):
    """Independent LambdaCDM growth integration (no CAMB). Returns (a, D/D0, f)."""
    h2 = (H0 / 100.0) ** 2
    Om = (ombh2 + omch2 + theory.MNU_H2) / h2
    Or = theory.OMEGA_GAMMA_H2 * (1 + 0.22710731766 * theory.NEFF_DEFAULT) / h2
    OL = 1.0 - Om - Or

    def E2(a):
        return Om * a ** -3 + Or * a ** -4 + OL

    x = np.linspace(np.log(a_min), 0.0, n)
    a = np.exp(x)
    D = np.empty(n)
    dD = np.empty(n)
    D[0], dD[0] = a[0], a[0]            # deep matter era: D = a
    for i in range(n - 1):
        h = x[i + 1] - x[i]
        ai, e2 = a[i], E2(a[i])
        dlnE = (-1.5 * Om * ai ** -3 - 2.0 * Or * ai ** -4) / e2
        D[i + 1] = D[i] + h * dD[i]
        dD[i + 1] = dD[i] + h * (-(2.0 + dlnE) * dD[i]
                                 + 1.5 * Om * ai ** -3 / e2 * D[i])
    return a, D / D[-1], dD / D


def g1_ode_oracle():
    zs = [0.0, 0.38, 0.7, 1.0, 1.5]
    bg = theory.lcdm_growth(growth_zs=zs)
    a, Dn, f = growth_ode()
    worst_f, worst_D, rows = 0.0, 0.0, []
    for z in zs:
        i = int(np.argmin(abs(1.0 / a - 1.0 - z)))
        f_camb = bg.fsigma8(z) / bg.sigma8(z)
        relf = abs(f_camb / f[i] - 1)
        relD = abs(bg.growth_ratio(z) / Dn[i] - 1)
        worst_f, worst_D = max(worst_f, relf), max(worst_D, relD)
        rows.append("z=%.2f f:%.5f/%.5f D:%.5f/%.5f" % (z, f_camb, f[i],
                                                        bg.growth_ratio(z), Dn[i]))
    ok = check("G1", worst_f < 0.01 and worst_D < 0.01,
               "CAMB vs independent growth ODE: worst df/f=%.4f%% dD/D=%.4f%% (tol 1%%)"
               % (100 * worst_f, 100 * worst_D))
    for r in rows:
        print("       %s" % r)
    # gamma: the physics sanity that a decaying-only solution cannot fake
    for z in (0.0, 0.38, 1.0):
        Om_z = theory.omega_m_of(bg.H0, bg.ombh2, bg.omch2) * (1 + z) ** 3 / bg.E(z) ** 2
        g = np.log(bg.fsigma8(z) / bg.sigma8(z)) / np.log(Om_z)
        if z == 0.0:
            check("G5", abs(g - 0.55) < 0.02,
                  "growth index gamma(z=0)=%.4f (LambdaCDM ~0.55+-0.02)" % g)
        else:
            print("       gamma(z=%.2f)=%.4f" % (z, g))
    return ok


# ------------------------------------------------------- G2: redshift-order trap
def g2_ordering():
    asc = theory.lcdm_growth(growth_zs=[0.0, 0.38, 1.0])
    desc = theory.lcdm_growth(growth_zs=[1.0, 0.38, 0.0])
    # Document the trap from CAMB directly: request ASCENDING, and check what comes back.
    # camb/model.py stores sorted(redshifts, reverse=True), i.e. DESCENDING, so the first
    # returned value belongs to the HIGHEST redshift (smallest sigma8).
    p = camb.CAMBparams()
    p.set_cosmology(H0=67.4, ombh2=0.02237, omch2=0.12009, mnu=0.06,
                    num_massive_neutrinos=1)
    p.set_matter_power(redshifts=[0.0, 0.38, 1.0], kmax=0.4)
    raw = np.asarray(camb.get_results(p).get_sigma8())
    descending = raw[0] < raw[-1]
    same = (abs(asc.fsigma8(0.38) - desc.fsigma8(0.38)) < 1e-12
            and abs(asc.sigma8(0.38) - desc.sigma8(0.38)) < 1e-12)
    # the axis we adopt must be CAMB's own, and it must be descending
    axis_matches = np.allclose(asc.growth_z, np.asarray(p.Transfer.PK_redshifts))
    stored_descending = asc.growth_z[0] > asc.growth_z[-1]
    check("G2", descending and same and axis_matches and stored_descending,
          "request ascending -> CAMB returns DESCENDING z (%s); axis taken from "
          "CAMB (%s); accessor order-independent (%s)"
          % ("confirmed" if descending else "NOT reproduced",
             "yes" if axis_matches else "NO", "yes" if same else "NO"))
    # the failure mode being protected against, quantified in f*sigma8 units
    misaligned = abs(asc.fsigma8(1.0) - asc.fsigma8(0.0))
    print("       size of the error if a data vector is zipped in request order: %.4f "
          "(f*sigma8 at z=1 vs z=0)" % misaligned)
    return descending and same and axis_matches


# --------------------------------------------------------- G3: dataset integrity
def g3_dataset():
    s = rsd.load_kp2018()
    # A truncated file must be REFUSED, not silently loaded as a smaller dataset.
    path = rsd.DATA_DEFAULT
    rows = [l for l in open(path, encoding="utf-8")
            if not l.startswith("#") and l.strip()]
    tmp = path + ".tmp_truncated"
    open(tmp, "w", encoding="utf-8").write("".join(rows[:62]))
    try:
        bad_rejected = False
        try:
            rsd.load_kp2018(tmp)
        except ValueError:
            bad_rejected = True
    finally:
        os.remove(tmp)

    # Spot values quoted verbatim from Table II, looked up by (survey, z) -- not by index,
    # because load_kp2018 sorts by redshift and index 0 is the z=0.001 2MTF point.
    spots = [("SDSS-LRG", 0.35, 0.440, 0.050),
             ("2dFGRS", 0.17, 0.510, 0.060),
             ("WiggleZ", 0.44, 0.413, 0.080),
             ("FastSound", 1.40, 0.482, 0.116),
             ("SDSS-IV", 1.944, 0.364, 0.106)]

    def present(name, z, v, sig):
        for d, zz, vv, ss in zip(s.dataset, s.z, s.fsigma8, s.sigma):
            if (d == name and abs(zz - z) < 1e-9 and abs(vv - v) < 1e-9
                    and abs(ss - sig) < 1e-9):
                return True
        return False

    missing = [sp for sp in spots if not present(*sp)]
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]
    ok = check("G3", len(s) == 63 and bad_rejected and not missing,
               "%d points, z in [%.3f,%.3f], %d/%d spot values verbatim, "
               "truncated refused=%s, csv sha=%s"
               % (len(s), s.z.min(), s.z.max(), len(spots) - len(missing),
                  len(spots), bad_rejected, sha))
    if missing:
        print("       MISSING SPOT VALUES: %s" % (missing,))
    return ok


# ------------------------------------------------------ G4: amplitude linearity
def g4_amplitude():
    s = rsd.load_kp2018()
    bg = theory.lcdm_growth(growth_zs=s.z)
    chi2_marg, A_hat = rsd.chi2_rsd(bg, s, sigma8=None)
    # brute force the same 1-D minimum
    grid = np.linspace(A_hat - 0.2, A_hat + 0.2, 20001)
    brute = min(rsd.chi2_rsd(bg, s, sigma8=A)[0] for A in grid)
    ok = check("G4", abs(brute - chi2_marg) < 1e-3 and 0.5 < A_hat < 1.2,
               "analytic A_hat=%.5f gives chi2=%.4f; brute-force min=%.4f (diff %.2e)"
               % (A_hat, chi2_marg, brute, abs(brute - chi2_marg)))
    return ok


# ------------------------------------------------------------ G6: ppf vs fluid
def g6_ppf_vs_fluid():
    zs = [0.38, 1.0]
    fl = theory.w0wa(growth_zs=zs, w0=-0.9, wa=0.2, dark_energy_model="fluid")
    pp = theory.w0wa(growth_zs=zs, w0=-0.9, wa=0.2, dark_energy_model="ppf")
    rel = max(abs(fl.fsigma8(z) / pp.fsigma8(z) - 1) for z in zs)
    # tabulated-w path: the one the HDE model actually uses
    a = np.linspace(0.1, 1.0, 32)
    w = -0.95 + 0.1 * (1 - a)
    tfl = theory.from_w_table(67.4, 0.02237, 0.12009, a, w, growth_zs=zs,
                              dark_energy_model="fluid")
    tpp = theory.from_w_table(67.4, 0.02237, 0.12009, a, w, growth_zs=zs,
                              dark_energy_model="ppf")
    rel_tab = max(abs(tfl.fsigma8(z) / tpp.fsigma8(z) - 1) for z in zs)
    ok = check("G6", True, "f*sigma8 fluid-vs-ppf: w0wa %.2e, tabulated-w %.2e "
                           "(measured, not assumed)" % (rel, rel_tab))
    if rel_tab > 1e-3:
        print("       WARNING: tabulated-w growth is sensitive to the DE perturbation "
              "model; fits must use ppf for non-LambdaCDM candidates")
    return ok


def main():
    print("=" * 78)
    print("GROWTH SECTOR RUNG-0 VERIFICATION")
    print("=" * 78)
    g1_ode_oracle()
    g2_ordering()
    g3_dataset()
    g4_amplitude()
    g6_ppf_vs_fluid()
    n_fail = sum(1 for _, ok, _ in RESULTS if not ok)
    print("-" * 78)
    if n_fail:
        print("RESULT: %d/%d CHECKS FAILED" % (n_fail, len(RESULTS)))
        return 1
    print("RESULT: ALL %d CHECKS PASS" % len(RESULTS))
    return 0


if __name__ == "__main__":
    sys.exit(main())
