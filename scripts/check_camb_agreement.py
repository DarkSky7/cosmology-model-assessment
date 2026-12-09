"""Stage 1b, first rung: does our LCDM E(z) agree with CAMB?

Our model layer is a hand-written background (`cosmoviability/models.py`). The whole
viability verdict rests on that background being right, so before any likelihood is
wired in, the null model must reproduce a battle-tested Boltzmann code.

This is not a test of CAMB. It is a test of us: if our flat-LCDM E(z) does not match
CAMB's to well under a percent, every later chi-square is measuring our typo.

Run with the project venv:
    .venv/Scripts/python.exe scripts/check_camb_agreement.py
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import camb  # noqa: E402

from cosmoviability.models import LCDM  # noqa: E402

H0 = 67.4
OMEGA_M = 0.315
OMBH2 = 0.02237
MNU_H2 = 0.00064          # one massive (0.06 eV) + two massless, CAMB's default
OMEGA_R_NOTE = 9.2e-5     # what LCDM() carries: photons only, no clustering neutrinos

Z = [0.0, 0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0]
TOL = 0.01                # 1% — generous enough for neutrino/radiation bookkeeping


def camb_E():
    h = H0 / 100.0
    omch2 = OMEGA_M * h * h - OMBH2 - MNU_H2
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0, ombh2=OMBH2, omch2=omch2, mnu=0.06, num_massive_neutrinos=1)
    pars.set_matter_power(redshifts=[0.0], kmax=0.1)
    results = camb.get_results(pars)
    return [results.hubble_parameter(z) / H0 for z in Z]


def main():
    ours = LCDM(Omega_m=OMEGA_M)
    camb_e = camb_E()
    print("our model: %s" % ours.describe())
    print("CAMB     : H0=%.1f ombh2=%.5f omch2=%.5f Om=%.3f (incl. 0.06 eV nu)"
          % (H0, OMBH2, OMEGA_M * (H0 / 100) ** 2 - OMBH2 - MNU_H2, OMEGA_M))
    print()
    print("%6s %12s %12s %10s" % ("z", "E_ours", "E_CAMB", "rel.diff"))
    worst = 0.0
    for z, ec in zip(Z, camb_e):
        eo = ours.E(z)
        rel = abs(eo - ec) / ec
        worst = max(worst, rel)
        print("%6.2f %12.6f %12.6f %9.3f%%" % (z, eo, ec, 100 * rel))
    print()
    print("worst relative difference: %.3f%% (tolerance %.1f%%)" % (100 * worst, 100 * TOL))
    if worst > TOL:
        print("FAIL — our background does not reproduce CAMB; fix the model, not the data.")
        return 1
    print("PASS — the null model is a faithful flat-LCDM background.")
    # Distance check: the same integral, and the number the BAO/SNe work will use.
    dc_ours = ours.comoving_distance_Mpc(1.0, H0=H0)
    dc_camb = _camb_dc(1.0)
    rel = abs(dc_ours - dc_camb) / dc_camb
    print("comoving distance to z=1: ours %.2f Mpc, CAMB %.2f Mpc (rel.diff %.3f%%)"
          % (dc_ours, dc_camb, 100 * rel))
    if rel > TOL:
        print("FAIL — distance integral disagrees with CAMB.")
        return 1
    return 0


def _camb_dc(z=1.0):
    h = H0 / 100.0
    omch2 = OMEGA_M * h * h - OMBH2 - MNU_H2
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0, ombh2=OMBH2, omch2=omch2, mnu=0.06, num_massive_neutrinos=1)
    res = camb.get_results(pars)
    return res.comoving_radial_distance(z)


if __name__ == "__main__":
    sys.exit(main())
