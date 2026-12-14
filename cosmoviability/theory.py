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


def growth_axis(growth_zs=None):
    """The redshift grid CAMB will actually use for growth, ascending, z=0 included.

    Kept as one function so the axis handed to `set_matter_power` is computed once.
    `Background` still prefers the axis CAMB reports back over this reconstruction --
    see the comment in `Background.__init__` for why.
    """
    zs = [] if growth_zs is None else [float(z) for z in growth_zs]
    return np.array(sorted(set([0.0] + zs)), dtype=float)


def _base_params(H0, ombh2, omch2, growth_zs=None, dark_energy_model=None):
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=H0, ombh2=ombh2, omch2=omch2, mnu=0.06,
                       num_massive_neutrinos=1)
    # Growth (f*sigma8) is rung on the SAME run as the background, so a growth
    # residual can never be a difference of Boltzmann runs. Redshifts are sorted
    # ascending BEFORE the call for a reason -- see `GrowthMixin`: CAMB re-sorts
    # them internally and returns sigma8/fsigma8 in ITS order, not the caller's,
    # which silently misaligns a data vector if you zip in the order you asked for.
    pars.set_matter_power(redshifts=list(growth_axis(growth_zs)), kmax=0.4)
    return pars



class Background:
    """CAMB results in the units a likelihood uses, plus the identity of the run.

    Everything a fit needs is read from one object so that the controls and the model
    cannot accidentally be evaluated with different conventions (Mpc vs Mpc/h was the
    classic way to get a 15% "detection").
    """

    def __init__(self, results, H0, ombh2, omch2, label, w_at_0=None,
                 growth_z=None):
        self._r = results
        self.H0 = H0
        self.ombh2 = ombh2
        self.omch2 = omch2
        self.label = label
        self.w_at_0 = w_at_0
        self._derived = results.get_derived_params()
        # Growth arrays come back from CAMB in ITS OWN redshift order, which is not the
        # order the caller asked for -- and the order CAMB *prints* is a lie.
        # camb/model.py does `zs = sorted(redshifts, reverse=True)` and then prints
        # "redshifts have been re-sorted (earliest first)". The stored PK_redshifts --
        # and therefore the order of get_sigma8()/get_fsigma8() -- is DESCENDING in z.
        #
        # So read the axis from CAMB itself instead of recomputing it. A recomputed axis
        # is a second implementation of the same convention, and here it silently
        # disagreed with the first: an ascending axis against descending arrays, which
        # happened to give the right answer only for the middle element of a 3-z run.
        if growth_z is None:
            self.growth_z = np.asarray([], dtype=float)
        else:
            axis = getattr(getattr(results, "Params", None), "Transfer", None)
            axis = getattr(axis, "PK_redshifts", None)
            self.growth_z = np.asarray(
                axis if axis is not None else growth_z, dtype=float)
        if len(self.growth_z):
            self._s8 = np.asarray(results.get_sigma8(), dtype=float)
            self._fs8 = np.asarray(results.get_fsigma8(), dtype=float)
            if len(self._s8) != len(self.growth_z):
                raise RuntimeError("growth array length %d != redshift axis %d"
                                   % (len(self._s8), len(self.growth_z)))

    # -- growth --------------------------------------------------------------
    def _growth_index(self, z):
        i = int(np.argmin(np.abs(self.growth_z - float(z))))
        if abs(self.growth_z[i] - float(z)) > 1e-9:
            raise ValueError(
                "z=%g was not computed in this run; available: %s"
                % (z, np.array2string(self.growth_z, precision=4)))
        return i

    def sigma8(self, z):
        """sigma8(z). NOTE: CAMB returns sigma8(z) for the redshifts it computed."""
        return float(self._s8[self._growth_index(z)])

    def fsigma8(self, z):
        """f(z) * sigma8(z) = -d ln sigma8 / d ln(1+z) * sigma8(z)."""
        return float(self._fs8[self._growth_index(z)])

    def growth_ratio(self, z):
        """D(z)/D(0), measured as sigma8(z)/sigma8(0) -- linear theory, so exact."""
        return self.sigma8(z) / self.sigma8(0.0)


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
    """Native CAMB LambdaCDM -- the control, and the reference for the identity test."""
    res = camb.get_results(_base_params(H0, ombh2, omch2))
    return Background(res, H0, ombh2, omch2, "camb:LCDM", w_at_0=-1.0)


def lcdm_growth(H0=67.4, ombh2=0.02237, omch2=0.12009, growth_zs=None):
    """LambdaCDM with f*sigma8 computed on the same run (the f-sigma8 control)."""
    res = camb.get_results(_base_params(H0, ombh2, omch2, growth_zs))
    return Background(res, H0, ombh2, omch2, "camb:LCDM+growth", w_at_0=-1.0,
                      growth_z=growth_axis(growth_zs))


def w0wa(H0=67.4, ombh2=0.02237, omch2=0.12009, w0=-1.0, wa=0.0,
         growth_zs=None, dark_energy_model=None):
    """Native CAMB w0waCDM -- the second control (two extra parameters vs LambdaCDM)."""
    pars = _base_params(H0, ombh2, omch2, growth_zs, dark_energy_model)
    kw = {"w": w0, "wa": wa}
    if dark_energy_model:
        kw["dark_energy_model"] = dark_energy_model
    pars.set_dark_energy(**kw)
    res = camb.get_results(pars)
    return Background(res, H0, ombh2, omch2,
                      "camb:w0waCDM(w0=%g,wa=%g)" % (w0, wa), w_at_0=w0,
                      growth_z=growth_axis(growth_zs))


def from_w_table(H0, ombh2, omch2, a, w, label="tabulated-w", growth_zs=None,
                 dark_energy_model=None):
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
    pars = _base_params(H0, ombh2, omch2, growth_zs, dark_energy_model)
    kw = {"use_tabulated_w": True, "wde_a_array": a, "wde_w_array": w}
    if dark_energy_model:
        kw["dark_energy_model"] = dark_energy_model
    pars.set_dark_energy(**kw)
    res = camb.get_results(pars)
    return Background(res, H0, ombh2, omch2, label,
                      w_at_0=float(np.interp(1.0, a, w)),
                      growth_z=growth_axis(growth_zs))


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


def from_model(model, H0, ombh2, omch2, n=64, a_min=1e-3, label=None,
               growth_zs=None, dark_energy_model=None):
    """Run a `models.Model` through CAMB with Omega_m fixed by the CAMB densities."""
    rebuilt = rebuild_with_densities(model, omega_m_of(H0, ombh2, omch2),
                                     omega_r_of(H0))
    a, w = w_table_from_model(rebuilt, n=n, a_min=a_min)
    return from_w_table(H0, ombh2, omch2, a, w,
                        label=label or ("model:%s" % getattr(rebuilt, "name", "?")),
                        growth_zs=growth_zs, dark_energy_model=dark_energy_model)
