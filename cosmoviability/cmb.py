"""Compressed-CMB legs for the viability harness (Stage 2).

Why compressed priors rather than a Planck likelihood
-----------------------------------------------------
The harness fits a background-only H(z).  What the CMB contributes to a w0-wa
constraint is, to a very good approximation, an anchor on three early-Universe
quantities, and both DESI and the CMB literature publish exactly that
compression.  Using a published compression instead of re-deriving it from a
Planck likelihood file means (a) no clik (absent on this box), (b) ~10-30 ms per
evaluation instead of a Boltzmann spectrum, and (c) a *published target number*
to reproduce -- which is what Stage 2 is for.

Two independent compressions are implemented, because agreement between them is
itself a result:

  DESIEarlyUniverseCMB   (theta*, omega_b, omega_bc)   DESI DR2, arXiv:2503.14738 App. A
  CHW2019DistancePriors  (R, l_A, omega_b)            Chen-Huang-Wang, arXiv:1808.05724 Table I

DESI's own appendix says they tested the second (R/l_A/omega_b) against the
first and found the results "very consistent" -- our job is to check that on our
own harness rather than take their word for it.

Definitions (flat universe; CAMB-provided quantities)
    theta_star = r_s(z*) / D_M(z*)                (exact -- see the trap below)
    l_A        = pi * D_M(z*) / r_s(z*)  = pi / theta_star
    R          = sqrt(Omega_m) * H0 * D_M(z*) / c
    omega_bc   = omega_b + omega_c  (= ombh2 + omch2)

TRAP, measured 2026-12-12 -- do not "simplify" this:
  CAMB's `DAstar` derived parameter is **not** the proper angular diameter
  distance in Mpc.  At the Planck 2018 best fit it returns 13.8728 while the
  proper D_A(z*) is 12.7167 Mpc: it is D_M expressed in Gpc (D_M/1000).  Using it
  as D_A would put l_A out by a factor ~1090.  So D_M(z*) is taken from CAMB's
  comoving distance on a z-pool (below) and interpolated, and theta_* is formed
  as r_s/D_M.  Measured agreement with a direct camb call: 7.6e-7 relative.

  (A near-miss worth recording: an earlier draft of this module blamed a 0.18%
  theta_* discrepancy on cobaya's `thetastar` being the theta_MC fitting formula.
  It was not -- the two numbers had simply been computed at H0 = 68.0 and
  H0 = 67.36.  Check the cosmology before blaming the API.)

A second, honest caveat: at the Planck 2018 best-fit cosmology our exact l_A is
301.729, while CHW's published Table-I mean is 301.471 +- 0.090 (a 2.9 sigma
offset).  R agrees at -0.05 sigma and DESI's (theta*, omega_b, omega_bc) prior
agrees at <=1 sigma, so the offset is in CHW's l_A column, not in our geometry.
It is recorded and reported, not fitted away -- see verify_cmb.py V3.

Citation hygiene: the DESI numbers are DESI DR2 Eq. A1/A2 (v3, PRD 112, 083515),
who take the compression from Ge et al. 2025 (arXiv:2411.06000), CamSpec
likelihood, marginalised over late-time effects.
"""

import numpy as np

C_KMS = 299792.458  # km/s

# Redshift pool for D_M(z*). z* is model-dependent (CAMB gives ~1089-1091), so a
# fixed grid plus linear interpolation is used; at 1-unit spacing the
# interpolation error in D_M is <1e-2 Mpc, i.e. <1e-7 in theta_*.
Z_POOL = [float(z) for z in np.arange(1000.0, 1200.5, 1.0)]

# --------------------------------------------------------------------------
# DESI DR2 Appendix A, Eq. A1 / A2 -- gaussian prior from Ge et al. 2025
# (arXiv:2411.06000), CamSpec likelihood, marginalised over late-time effects.
# Order: (theta_*, omega_b, omega_bc)
# --------------------------------------------------------------------------
DESI_EU_NAMES = ("theta_star", "ombh2", "omegbc")
DESI_EU_MU = np.array([0.01041, 0.02223, 0.14208])
DESI_EU_COV = 1e-9 * np.array([
    [0.006621, 0.12444, -1.1929],
    [0.12444, 21.344, -94.001],
    [-1.1929, -94.001, 1488.4],
])

# --------------------------------------------------------------------------
# Chen, Huang & Wang 2019 (arXiv:1808.05724) Table I, Lambda-CDM column:
# Planck 2018 TT,TE,EE+lowE.  Order: (R, l_A, omega_b h^2)
# The 3x3 block is the correct marginalisation over ns: for a gaussian joint,
# dropping rows/cols of the covariance IS marginalising.
# --------------------------------------------------------------------------
CHW_NAMES = ("R", "l_A", "ombh2")
CHW_MU = np.array([1.7502, 301.471, 0.02236])
CHW_SIGMA = np.array([0.0046, 0.090, 0.00015])
CHW_CORR = np.array([
    [1.00, 0.46, -0.66],
    [0.46, 1.00, -0.33],
    [-0.66, -0.33, 1.00],
])
CHW_COV = np.outer(CHW_SIGMA, CHW_SIGMA) * CHW_CORR

# Published targets this leg is graded against (DESI DR2, arXiv:2503.14738 v3).
#   Eq. 23: DESI BAO alone             w0 = -0.48 (+0.35/-0.17), wa < -1.34
#   Eq. 24: DESI + (theta*,wb,wbc)_CMB w0 = -0.43 +- 0.22,  wa = -1.72 +- 0.64
#   Eq. 25: DESI + full CMB            w0 = -0.42 +- 0.21,  wa = -1.75 +- 0.58
# Table V (marginalised posteriors) -- the rows we grade against:
#   LCDM    DESI+CMB : Om = 0.3027 +- 0.0036, H0 = 68.17 +- 0.28
#   w0wa    DESI+(theta*,wb,wbc)_CMB : Om = 0.353 +- 0.022,
#           H0 = 63.7 (+1.7/-2.2), w0 = -0.43 +- 0.22, wa = -1.72 +- 0.64
DESI_EQ24_W0 = (-0.43, 0.22)
DESI_EQ24_WA = (-1.72, 0.64)
DESI_EQ25_W0 = (-0.42, 0.21)
DESI_EQ25_WA = (-1.75, 0.58)
DESI_TABV_LCDM_DESI_CMB = {"omega_m": (0.3027, 0.0036), "H0": (68.17, 0.28)}
DESI_TABV_W0WA_DESI_CMB = {"omega_m": (0.353, 0.022),
                           "H0": (63.7, 2.2),      # asymmetric +1.7/-2.2, symmetric part used
                           "w": DESI_EQ24_W0, "wa": DESI_EQ24_WA}


def predict(rstar, DM_star, omegam, H0, ombh2, omch2):
    """Compressed CMB observables implied by a background + CAMB thermodynamics.

    rstar     comoving sound horizon at last scattering, Mpc                 (CAMB)
    DM_star   comoving distance to last scattering, Mpc                     (CAMB, z-pool)
    omegam    total matter density fraction today                           (CAMB)
    H0        km/s/Mpc
    """
    vals = dict(rstar=rstar, DM_star=DM_star, omegam=omegam, H0=H0,
                ombh2=ombh2, omch2=omch2)
    for k, v in vals.items():
        if not np.isfinite(float(v)):
            raise ValueError("non-finite %s=%r -- refusing to return a prior value" % (k, v))
    if float(DM_star) <= 0 or float(rstar) <= 0:
        raise ValueError("non-physical geometry: rstar=%r DM_star=%r" % (rstar, DM_star))
    theta_star = float(rstar) / float(DM_star)
    return {
        "theta_star": theta_star,
        "R": float(np.sqrt(float(omegam)) * float(H0) * float(DM_star) / C_KMS),
        "l_A": float(np.pi / theta_star),
        "ombh2": float(ombh2),
        "omegbc": float(ombh2) + float(omch2),
        "DM_star_Mpc": float(DM_star),
    }


def chi2_prior(values, mu, cov):
    """chi2 of a gaussian prior; refuses non-finite input instead of returning nan."""
    x = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(x)):
        raise ValueError("non-finite values in prior evaluation: %r" % (x,))
    d = x - np.asarray(mu, dtype=float)
    return float(d @ np.linalg.solve(np.asarray(cov, dtype=float), d))


def _make_classes():
    from cobaya.likelihood import Likelihood

    class _CompressedCMB(Likelihood):
        """Shared plumbing: requirements, refusal, and a recorded last prediction."""

        names = ()
        mu = None
        cov = None

        def get_requirements(self):
            # comoving_radial_distance as a z-pool: see the TRAP note in the module
            # docstring for why thetastar is deliberately NOT requested.
            return {"comoving_radial_distance": {"z": Z_POOL},
                    "rstar": None, "zstar": None, "omegam": None,
                    "H0": None, "ombh2": None, "omch2": None}

        def _predict(self):
            g = self.provider.get_param
            zstar = float(g("zstar"))
            dm_grid = np.asarray(self.provider.get_comoving_radial_distance(Z_POOL),
                                 dtype=float)
            DM = float(np.interp(zstar, Z_POOL, dm_grid))
            return predict(rstar=g("rstar"), DM_star=DM, omegam=g("omegam"),
                           H0=g("H0"), ombh2=g("ombh2"), omch2=g("omch2"))

        def logp(self, **params_values):
            try:
                p = self._predict()
                chi2 = chi2_prior([p[n] for n in self.names], self.mu, self.cov)
            except Exception:
                # No theory state (prior rejected) or a non-physical cosmology.
                return -np.inf
            self._last = dict(p, chi2=chi2)
            return -0.5 * chi2

    class DESIEarlyUniverseCMB(_CompressedCMB):
        r"""DESI DR2 early-Universe CMB prior on :math:`(\theta_*,\omega_b,\omega_{bc})`.

        arXiv:2503.14738 Eq. A1/A2.  Three gaussian constraints, so it counts as
        three data points in any dof.
        """

        names = DESI_EU_NAMES
        mu = DESI_EU_MU
        cov = DESI_EU_COV

    class CHW2019DistancePriors(_CompressedCMB):
        r"""Planck-2018 distance priors on :math:`(R, l_A, \omega_b h^2)`.

        Chen, Huang & Wang 2019, arXiv:1808.05724 Table I (Lambda-CDM column).
        Independent of DESIEarlyUniverseCMB: different compression, different
        source paper -- agreement between them is a real cross-check.
        """

        names = CHW_NAMES
        mu = CHW_MU
        cov = CHW_COV

    return DESIEarlyUniverseCMB, CHW2019DistancePriors


DESIEarlyUniverseCMB, CHW2019DistancePriors = _make_classes()

N_DESI_EU = 3    # gaussian constraints = data points
N_CHW = 3
