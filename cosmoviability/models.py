#!/usr/bin/env python3
"""Model layer for the cosmology viability assessor — Stage 1a.

WHAT THIS IS
    The ONLY genuinely new physics in this project is a mapping from a model's
    parameters to a background expansion history H(z). Everything else (likelihoods,
    samplers, evidence, plots) already exists in Cobaya/CLASS/getdist. So this module
    is deliberately small: two reference models and one "bring your own H(z)" adapter.

MODELS PROVIDED
    LCDM              — the null hypothesis. Every verdict is reported RELATIVE to it.
    HolographicDE     — Li (2004) event-horizon holographic dark energy, i.e. the
                        Cohen–Kaplan–Nelson bound rho_DE = 3 c^2 M_p^2 / R_h^-2
                        evaluated on the FUTURE EVENT horizon. One free parameter c.
    TabulatedH        — a user model supplied as (z, H) samples. This is the interface
                        a proposal should implement: no perturbation theory required
                        for a background-only screening verdict.

THE PHYSICS, AND THE TRAP IN IT
    For holographic DE the evolution equation is
        dOmega_DE/d ln a = Omega_DE (1 - Omega_DE) (1 + 2 sqrt(Omega_DE)/c)
        E(a)^2 = (Omega_m0 a^-3 + Omega_r0 a^-4) / (1 - Omega_DE(a))
        w_DE(a) = -1/3 - (2/(3c)) sqrt(Omega_DE(a))

    Note what w_DE(a) does NOT do: c -> infinity does NOT give Lambda. It gives
    w -> -1/3. The LambdaCDM limit is c = 1 *in the DE-saturated limit*
    (sqrt(Omega_DE) -> 1 => w -> -1/3 - 2/3 = -1). Stating "c = 1 is exactly LambdaCDM"
    without that qualifier is the single most common overstatement in this literature,
    so `LCDM_limit_note()` exists to say it precisely, and the tests pin it.

    Because Omega_m0 is then fixed by flatness (Omega_m0 = 1 - Omega_DE(a=1)), c is the
    only shape parameter. This is why the Bayes factor inevitably penalises this family
    for one extra parameter unless the data pull c away from its Lambda-like value.

HONESTY RULES BAKED IN
    * Nothing here asserts viability. It produces H(z) and w(z). The verdict belongs to
      the likelihood layer, and the report must state priors and convergence.
    * TabulatedH refuses to extrapolate outside the supplied range instead of quietly
      returning a spline tail — an extrapolated H(z) is how a model "fits" data it never
      described.
"""
from __future__ import annotations

import math

C_KM_S = 299792.458


def _trapz(y, x):
    """Trapezoid rule — avoids requiring numpy for the model layer alone."""
    total = 0.0
    for i in range(1, len(x)):
        total += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1])
    return total


class Model:
    """Common interface: E(z) = H(z)/H0, w(z), and a validity statement."""

    name = "model"
    params = {}
    #: constructor arguments that are this model's OWN physics, as opposed to the
    #: cosmological densities (Omega_m/Omega_r) that a Boltzmann code must dictate.
    #: `theory.rebuild_with_densities` uses this so a model can never double-count
    #: the matter density.
    free_knobs = ()

    def E(self, z):                      # noqa: N802 - physics notation
        raise NotImplementedError

    def H(self, z, H0=67.4):
        return H0 * self.E(z)

    def w(self, z):                      # noqa: N802
        return -1.0

    def describe(self):
        bits = ", ".join("%s=%g" % (k, v) for k, v in sorted(self.params.items()))
        return "%s(%s)" % (self.name, bits)

    def comoving_distance_Mpc(self, z, H0=67.4):
        """Line-of-sight comoving distance D_C = (c/H0) * integral dz'/E(z').

        Kept in the base class so every model answers it the same way -- this is what
        BAO D_M/r_d and SNe distance-modulus comparisons are built on.
        """
        n = 400
        zs = [z * i / n for i in range(n + 1)]
        inv = [1.0 / (H0 * self.E(zz)) for zz in zs]
        return C_KM_S * _trapz(inv, zs)


class LCDM(Model):
    """Flat LambdaCDM. The reference every other model is judged against."""

    name = "LCDM"

    def __init__(self, Omega_m=0.315, Omega_r=9.2e-5):
        if not 0 < Omega_m < 1:
            raise ValueError("Omega_m must be in (0,1) for a flat universe")
        self.Omega_m = Omega_m
        self.Omega_r = Omega_r
        self.params = {"Omega_m": Omega_m, "Omega_r": Omega_r}

    def E(self, z):
        a = 1.0 / (1.0 + z)
        return math.sqrt(self.Omega_m * a ** -3 + self.Omega_r * a ** -4
                         + (1.0 - self.Omega_m - self.Omega_r))

    def Omega_DE(self, z):
        return 1.0 - self.Omega_m - self.Omega_r


class HolographicDE(Model):
    """Li (2004) event-horizon holographic dark energy, flat: parameters (Omega_m, c).

    WHY THE INITIAL CONDITION IS TODAY, NOT THE EARLY UNIVERSE
        The ODE dOmega/dx = Omega(1-Omega)(1+2 sqrt(Omega)/c) is autonomous and its
        fixed point at Omega = 0 is *stable going backwards in time*. Integrating
        FORWARD from an early epoch with Omega(a_min) = 1e-8 never grows enough to reach
        a realistic Omega_DE today (measured 2026-12-08: it lands at ~1e-5 for every c),
        so a forward integration silently returns a matter-only universe. The standard
        and correct setup fixes Omega_DE today = 1 - Omega_m - Omega_r and integrates
        BACKWARD. c then controls the shape of w(z), not the amount of DE.
    """

    name = "HolographicDE"
    free_knobs = ("c",)

    def __init__(self, Omega_m=0.315, c=1.0, Omega_r=9.2e-5, a_min=1e-3, steps=4000):
        if c <= 0:
            raise ValueError("c must be > 0")
        if not 0 < Omega_m < 1:
            raise ValueError("Omega_m must be in (0,1) for a flat universe")
        self.c = c
        self.Omega_m = Omega_m
        self.Omega_r = Omega_r
        self.a_min = a_min
        self.Omega_DE0 = 1.0 - Omega_m - Omega_r
        self._x = []
        self._om = []
        self._integrate(steps)
        self.params = {"Omega_m": Omega_m, "c": c,
                       "Omega_DE0": self.Omega_DE0}

    # -- ODE -----------------------------------------------------------------
    def _dOmega_dx(self, om):
        # negative for x < 0 would drive Omega below 0; the clamp keeps the physical
        # branch, and the ODE has a stable fixed point at Omega = 0
        return om * (1.0 - om) * (1.0 + 2.0 * math.sqrt(max(om, 0.0)) / self.c)

    def _integrate(self, steps):
        """RK4 backwards from x = 0 (today) to x = ln(a_min)."""
        x_min, x_max = math.log(self.a_min), 0.0
        dx = (x_max - x_min) / steps
        x, om = x_max, self.Omega_DE0
        self._x.append(x)
        self._om.append(om)
        for _ in range(steps):
            k1 = self._dOmega_dx(om)
            k2 = self._dOmega_dx(max(om - 0.5 * dx * k1, 0.0))
            k3 = self._dOmega_dx(max(om - 0.5 * dx * k2, 0.0))
            k4 = self._dOmega_dx(max(om - dx * k3, 0.0))
            om -= dx * (k1 + 2 * k2 + 2 * k3 + k4) / 6.0
            om = min(max(om, 0.0), 1.0)
            x -= dx
            self._x.append(x)
            self._om.append(om)
        # stored newest-first; flip so interpolation can assume ascending x
        self._x.reverse()
        self._om.reverse()

    def Omega_DE(self, z):
        target = -math.log(1.0 + z)
        if target <= self._x[0]:
            return self._om[0]
        if target >= self._x[-1]:
            return self._om[-1]
        # linear interpolation in ln a -- the table is dense, error is O(dx^2)
        lo, hi = 0, len(self._x) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self._x[mid] <= target:
                lo = mid
            else:
                hi = mid
        f = (target - self._x[lo]) / (self._x[hi] - self._x[lo])
        return self._om[lo] + f * (self._om[hi] - self._om[lo])

    # -- observables ---------------------------------------------------------
    def E(self, z):
        a = 1.0 / (1.0 + z)
        om = self.Omega_DE(z)
        denom = 1.0 - om
        if denom <= 1e-12:
            raise ValueError("Omega_DE -> 1: E(z) diverges at this c")
        return math.sqrt((self.Omega_m * a ** -3 + self.Omega_r * a ** -4) / denom)

    def w(self, z):
        om = self.Omega_DE(z)
        return -1.0 / 3.0 - (2.0 / (3.0 * self.c)) * math.sqrt(max(om, 0.0))


class TabulatedH(Model):
    """A user-supplied model as (z, H) samples — the "bring your own model" interface.

    Refuses to extrapolate. A model that only covers 0 < z < 2 and is asked about
    z = 3 must fail loudly, because a spline tail silently manufactures agreement with
    data the model never addressed.
    """

    name = "TabulatedH"

    def __init__(self, z, H, name=None):
        if len(z) != len(H) or len(z) < 3:
            raise ValueError("need matching z, H arrays with >= 3 samples")
        pairs = sorted(zip(z, H))
        self._z = [p[0] for p in pairs]
        self._H = [p[1] for p in pairs]
        self._H0 = self._H[0] if self._z[0] == 0.0 else None
        if name:
            self.name = name
        self.params = {"z_min": self._z[0], "z_max": self._z[-1], "n": len(self._z)}

    def H(self, z, H0=None):
        if z < self._z[0] - 1e-9 or z > self._z[-1] + 1e-9:
            raise ValueError("z=%g outside the tabulated range [%g, %g] — refusing to "
                             "extrapolate" % (z, self._z[0], self._z[-1]))
        for i in range(1, len(self._z)):
            if z <= self._z[i]:
                z0, z1 = self._z[i - 1], self._z[i]
                h0, h1 = self._H[i - 1], self._H[i]
                if z1 == z0:
                    return h1
                return h0 + (h1 - h0) * (z - z0) / (z1 - z0)
        return self._H[-1]

    def E(self, z):
        h0 = self._H0 if self._H0 else self.H(self._z[0])
        return self.H(z) / h0


def LCDM_limit_note():
    """The precise statement, because the loose one is everywhere."""
    return (
        "Holographic DE reaches Lambda only in the DE-saturated limit: w = -1/3 - "
        "2*sqrt(Omega_DE)/(3c), so c = 1 WITH Omega_DE -> 1 gives w = -1. Because the "
        "observed Omega_DE ~ 0.7, c = 1 predicts w ~ -0.89 today, not -1. Conversely "
        "c -> infinity gives w -> -1/3, NOT Lambda. Any 'c = 1 is exactly LambdaCDM' "
        "claim needs both qualifiers."
    )
