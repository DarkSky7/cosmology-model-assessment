"""Bridge from a background model to a real Boltzmann code — and the reason it exists.

WHY NOT JUST USE OUR OWN INTEGRALS
    `models.py` can compute E(z) and a comoving distance, and that is enough to *check*
    a background against CAMB (`scripts/check_camb_agreement.py`). It is not enough to
    put a model in front of BAO data: `bao.*` likelihoods need `r_drag`, the sound
    horizon at the drag epoch, which is early-universe physics no late-time background
    model can supply. Hand-rolling it would mean hand-rolling the recombination history.

    So the model is expressed as an equation of state w(a) and handed to CAMB via
    `set_dark_energy(use_tabulated_w=True, ...)`. CAMB then computes everything the
    likelihoods want, on the same code path the LambdaCDM and w0waCDM controls use.

WHY THAT IS THE RIGHT SHAPE, NOT A SHORTCUT
    The controls and the model then differ in exactly one object — the w(a) table — and
    in nothing else. That is what makes a delta-chi-square mean something: if the model
    path had its own distance integral, a difference between model and control could be
    a difference of integrators. Here it cannot be.

    It also buys a free, strict test: feed this code a model whose w(a) is exactly -1
    and it must reproduce CAMB's own LambdaCDM. See `scripts/verify_theory.py`.

CONSISTENCY RULE (the trap this module has to avoid)
    A model with a free Omega_m would be counted twice: once by its own w(a) and once by
    CAMB's densities. So Omega_m is never a free parameter here — it is derived from the
    CAMB parameters (`omega_m_of`) and passed into the model. The model contributes only
    the *shape* of w(a); the amount of dark energy comes from flatness and the densities.
"""

import math

import camb
import numpy as np

C_KM_S = 299792.458

# Omega_gamma h^2 for T_CMB = 2.7255 K, and the radiation density for the default
# Neff = 3.044. Only used to set the model's own Omega_r (a ~1e-4 correction to
# Omega_DE0); CAMB computes the radiation it actually evolves.
OMEGA_GAMMA_H2 = 2.469e-5
NEFF_DEFAULT = 3.044
MNU_H2 = 0.00064           # 0.06 eV, one massive neutrino: CAMB's default here


def omega_m_of(H0, ombh2, omch2, mnu_h2=MNU_H2):
    """Omega_m as CAMB defines it: clustered baryons + CDM + non-relativistic nu."""
    h2 = (H0 / 100.0) ** 2
    return (ombh2 + omch2 + mnu_h2) / h2


def omega_r_of(H0, ombh2=0.02237):
    """Omega_r for the model layer: photons plus relativistic neutrinos."""
    h2 = (H0 / 100.0) ** 2
    gamma = OMEGA_GAMMA_H2 * (ombh2 / 0.02237)   # T_CMB dependence is negligible here
    return gamma * (1.0 + 0.22710731766 * NEFF_DEFAULT) / h2


def _base_params(H0, ombh2, omch2):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, mnu=0.06,
                       num_massive_neutrinos=1)
    pars.set_matter_power(redshifts=[0.0], kmax=0.1)
    return pars


class Background:
    """CAMB results in the units a likelihood uses, plus the identity of the run.

    Everything a fit needs is read from one object so that the controls and the model
    cannot accidentally be evaluated with different conventions (Mpc vs Mpc/h was the
    classic way to get a 15% "detection").
    """

    def __init__(self, results, H0, ombh2, omch2, label, w_at_0=None):
        self._r = results
        self.H0 = H0
        self.ombh2 = ombh2
        self.omch2 = omch2
        self.label = label
        self.w_at_0 = w_at_0
        self._derived = results.get_derived_params()

    # -- expansion -----------------------------------------------------------
    def H(self, z):
        return self._r.hubble_parameter(z)

    def E(self, z):
        return self._r.hubble_parameter(z) / self.H0

    # -- distances (Mpc). Flat universe: D_M == D_C ---------------------------
    def D_C(self, z):
        return self._r.comoving_radial_distance(z)

    def D_M(self, z):
        return self._r.comoving_radial_distance(z)

    def D_A(self, z):
        return self._r.angular_diameter_distance(z)

    def D_L(self, z):
        return self._r.luminosity_distance(z)

    @property
    def rdrag(self):
        """Sound horizon at the drag epoch, Mpc (not Mpc/h — CAMB returns Mpc)."""
        return self._derived["rdrag"]

    def identity(self):
        """Print this in every fit: the right answer from the wrong cosmology is worthless."""
        return {"label": self.label, "H0": self.H0,
                "omega_m": omega_m_of(self.H0, self.ombh2, self.omch2),
                "rdrag_Mpc": self.rdrag, "w0": self.w_at_0}


def lcdm(H0=67.4, ombh2=0.02237, omch2=0.12009):
    """Native CAMB LambdaCDM — the control, and the reference for the identity test."""
    res = camb.get_results(_base_params(H0, ombh2, omch2))
    return Background(res, H0, ombh2, omch2, "camb:LCDM", w_at_0=-1.0)


def w0wa(H0=67.4, ombh2=0.02237, omch2=0.12009, w0=-1.0, wa=0.0):
    """Native CAMB w0waCDM — the second control (two extra parameters vs LambdaCDM)."""
    pars = _base_params(H0, ombh2, omch2)
    pars.set_dark_energy(w=w0, wa=wa)
    res = camb.get_results(pars)
    return Background(res, H0, ombh2, omch2,
                      "camb:w0waCDM(w0=%g,wa=%g)" % (w0, wa), w_at_0=w0)


def from_w_table(H0, ombh2, omch2, a, w, label="tabulated-w"):
    """CAMB run driven by an externally supplied w(a).

    `a` must be ascending and cover the range CAMB integrates over; `a_min` in
    `w_table_from_model` defaults to 1e-3 (z = 999), which is past every likelihood
    redshift and far enough back that the spline tail CAMB uses is a constant.
    """
    a = np.ascontiguousarray(a, dtype=float)
    w = np.ascontiguousarray(w, dtype=float)
    if a.ndim != 1 or w.shape != a.shape:
        raise ValueError("a and w must be 1-D arrays of equal length")
    if len(a) < 3:
        raise ValueError("need at least 3 (a, w) samples")
    if np.any(np.diff(a) <= 0):
        raise ValueError("a must be strictly ascending")
    if not (a[0] > 0 and a[-1] <= 1.0 + 1e-12):
        raise ValueError("a must lie in (0, 1]")
    pars = _base_params(H0, ombh2, omch2)
    pars.set_dark_energy(use_tabulated_w=True,
                         wde_a_array=a, wde_w_array=w)
    res = camb.get_results(pars)
    return Background(res, H0, ombh2, omch2, label,
                      w_at_0=float(np.interp(1.0, a, w)))


def w_table_from_model(model, n=64, a_min=1e-3):
    """Sample a model's w(z) on a scale-factor grid, ascending in a.

    The grid is uniform in ln a rather than in a, because w(a) for a tracking model
    varies smoothly in ln a and almost not at all near a = 1; a uniform-in-a grid
    wastes samples today and under-resolves the early universe.
    """
    if n < 3:
        raise ValueError("need at least 3 samples")
    lna = np.linspace(math.log(a_min), 0.0, n)
    a = np.exp(lna)
    z = 1.0 / a - 1.0
    w = np.array([model.w(float(zz)) for zz in z], dtype=float)
    if not np.all(np.isfinite(w)):
        raise ValueError("model produced a non-finite w(a)")
    return a, w


def rebuild_with_densities(model, Omega_m, Omega_r):
    """Re-instantiate a model with CAMB-derived densities, keeping its own free knobs.

    A model carrying its own Omega_m would double-count the matter density: its w(a)
    says how dark energy evolves, CAMB's ombh2/omch2 say how much matter there is.
    `free_knobs` is the model's declaration of which constructor arguments are its own
    physics (e.g. HolographicDE: `("c",)`) rather than cosmological densities.
    """
    cls = type(model)
    kw = {k: getattr(model, k) for k in getattr(model, "free_knobs", ())}
    kw["Omega_m"] = Omega_m
    kw["Omega_r"] = Omega_r
    try:
        return cls(**kw)
    except TypeError as exc:
        raise TypeError("cannot rebuild %s with CAMB densities: %s"
                        % (cls.__name__, exc)) from exc


def from_model(model, H0, ombh2, omch2, n=64, a_min=1e-3, label=None):
    """Run a `models.Model` through CAMB with Omega_m fixed by the CAMB densities."""
    rebuilt = rebuild_with_densities(model, omega_m_of(H0, ombh2, omch2),
                                     omega_r_of(H0))
    a, w = w_table_from_model(rebuilt, n=n, a_min=a_min)
    return from_w_table(H0, ombh2, omch2, a, w,
                        label=label or ("model:%s" % getattr(rebuilt, "name", "?")))
