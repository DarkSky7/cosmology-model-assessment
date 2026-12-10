"""Likelihood arithmetic, kept separate from any dataset.

Everything here is a pure function of a background provider, so the same code grades a
CAMB run, a tabulated model, and the analytic `models.LCDM` used in the synthetic tests.
That separation is deliberate: it is what lets the synthetic verification exercise the
*real* estimator (not a simplified copy of it) without paying for a Boltzmann code.

WHAT THIS DOES NOT DO
    It does not decide anything. It returns chi-square, dof, AIC and BIC. Whether a
    difference is a detection is the refusal layer's problem, and it is not a scalar.

THE MARGINALISED NUISANCE
    SNe distances carry an absolute-magnitude nuisance M that is degenerate with H0.
    Marginalising it analytically is exact for a flat prior and removes the classic
    failure where a minimiser wanders along the M-H0 ridge and reports whichever end it
    stopped at:

        chi2_min(M) = A - B^2 / C   with
        A = sum(r^2/s^2),  B = sum(r/s^2),  C = sum(1/s^2),  r = mb - mu
"""

import math

import numpy as np

C_KM_S = 299792.458
LN10 = math.log(10.0)


def distance_modulus(D_L_Mpc):
    """mu = 5 log10(D_L/10pc) = 5 log10(D_L[Mpc]) + 25."""
    D_L_Mpc = np.asarray(D_L_Mpc, dtype=float)
    if np.any(D_L_Mpc <= 0):
        raise ValueError("luminosity distance must be positive")
    return 5.0 * np.log10(D_L_Mpc) + 25.0


def chi2_sn(background, z, mb, mb_err):
    """Marginalised-over-M chi-square for a Hubble diagram."""
    z = np.asarray(z, dtype=float)
    mb = np.asarray(mb, dtype=float)
    s2 = np.asarray(mb_err, dtype=float) ** 2
    mu = distance_modulus(background.D_L(z)) if hasattr(background, "D_L") \
        else distance_modulus([background.D_L(float(zz)) for zz in z])
    r = mb - np.asarray(mu)
    A = float(np.sum(r * r / s2))
    B = float(np.sum(r / s2))
    C = float(np.sum(1.0 / s2))
    return A - B * B / C, B / C          # (chi2, best-fit M)


def chi2_bao(background, z, value, sigma, kind):
    """Diagonal chi-square for BAO observables.

    kind is "DM_over_rd" (comoving angular diameter distance / r_d) or "DH_over_rd"
    (c/H / r_d). Units are explicit in the names because Mpc-vs-Mpc/h is the single
    most common way a BAO pipeline reports a 15% "detection".
    """
    z = np.asarray(z, dtype=float)
    value = np.asarray(value, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    rd = background.rdrag
    if kind == "DM_over_rd":
        model = np.array([background.D_M(float(zz)) for zz in z]) / rd
    elif kind == "DH_over_rd":
        model = np.array([C_KM_S / background.H(float(zz)) for zz in z]) / rd
    else:
        raise ValueError("unknown BAO observable %r" % (kind,))
    return float(np.sum(((value - model) / sigma) ** 2))


def dof(n_data, n_free):
    d = n_data - n_free
    if d <= 0:
        raise ValueError("no degrees of freedom: %d data, %d free parameters"
                         % (n_data, n_free))
    return d


def aic(chi2, n_free):
    """AIC = chi2 + 2k. Penalises parameters; says nothing about priors."""
    return float(chi2) + 2.0 * n_free


def bic(chi2, n_free, n_data):
    """BIC = chi2 + k ln N. Prior-free but data-size dependent."""
    return float(chi2) + n_free * math.log(max(n_data, 1))


def delta(chi2_model, k_model, chi2_ref, k_ref, n_data):
    """The three numbers the report must show together, with their signs.

    AIC/BIC differences are reported as (model - reference): negative favours the model.
    """
    return {
        "delta_chi2": float(chi2_model - chi2_ref),
        "delta_aic": aic(chi2_model, k_model) - aic(chi2_ref, k_ref),
        "delta_bic": bic(chi2_model, k_model, n_data) - bic(chi2_ref, k_ref, n_data),
        "delta_dof": k_model - k_ref,
    }


def hubble_law_limit(background, z=0.01):
    """D_C ~ (c/H0) z at small z for ANY model — a whole-pipeline arithmetic check."""
    predicted = C_KM_S * z / background.H(0.0)
    return background.D_C(z), predicted
