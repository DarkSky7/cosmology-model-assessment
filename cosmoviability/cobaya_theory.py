"""Cobaya `Theory` wrapper: put a non-CAMB-native model on the same likelihoods.

WHY A WRAPPER AND NOT A NEW THEORY FROM SCRATCH
    The likelihoods we judge a model with (`bronze` SNe/BAO, the compressed CMB)
    need three products: `Hubble`, `angular_diameter_distance` and the *derived*
    `rdrag`. `rdrag` is recombination physics; no late-time background can supply
    it. Cobaya's CAMB theory already computes all three, on exactly the code path
    the LambdaCDM and w0waCDM controls use.

    So the wrapper subclasses Cobaya's own CAMB theory and changes ONE object:
    the w(a) that CAMB is handed. Everything else — parameter translation,
    product bookkeeping, derived parameters, the transfer/background split — is
    inherited untouched. That is what makes a delta-chi-square against the
    controls mean something: a model run and a control run differ in w(a) and in
    nothing else. A separate distance integral would make every difference
    ambiguous ("model or integrator?").

HOW IT HOOKS IN
    `cobaya.theories.camb.camb.CAMB.set(params_values_dict, state)` builds the
    CAMBparams for one parameter point; its helper theory (`CambTransfers`)
    calls it, then runs `camb.get_background`. Overriding `set` to append
    `params.set_dark_energy(use_tabulated_w=True, ...)` is the whole patch — the
    same call `theory.from_w_table` makes, so the fit path and the rung-0
    validation path feed CAMB through one function.

    Inputs arrive as `params_values_dict` (H0, ombh2, omch2, plus the model's own
    knobs), already translated to CAMB names by the parent class.

CONSISTENCY RULE (same as theory.py, stated again because it is the trap)
    Omega_m and Omega_r come from the CAMB densities, never from the model, so
    the matter density cannot be counted twice. Only the model's `free_knobs`
    (e.g. HolographicDE: `c`) are taken from the sampled parameters.

WHY `dark_energy_model: ppf` BY DEFAULT
    CAMB's fluid dark energy refuses a tabulated w(a) that crosses -1
    (`CAMBError: fluid dark energy model does not support w crossing -1`), and
    HolographicDE has w(0) < -1 for c < ~1 — measured 2026-12-16: c=0.8 gives
    w(0) = -1.023. ppf handles the crossing and costs ~21 ms per evaluation
    against ~0.2 ms for the fluid; for a background-only likelihood that is
    still ~20x cheaper than the data it is being fitted to. The region c < 1 is
    exactly where this model departs from LambdaCDM, so it is not skipped.

USAGE
    info = {
        "theory": {"cosmoviability.cobaya_theory.TabulatedW": {
            "model": "HolographicDE", "knobs": ["c"]}},
        "likelihood": {...},
        "params": {"H0": {...}, "omch2": {...}, "ombh2": 0.02237, "c": {...}, ...},
    }
    `models` must be a name in MODEL_REGISTRY; anything else raises at setup
    rather than silently fitting LambdaCDM.
"""

from __future__ import annotations

import numpy as np

from cobaya.theories.camb.camb import CAMB

from . import models as _models
from . import theory as _theory

#: Models the wrapper knows how to drive. A name not here is refused loudly:
#: a typo must never quietly turn into "no dark energy model" = LambdaCDM.
MODEL_REGISTRY = {
    "LCDM": _models.LCDM,
    "HolographicDE": _models.HolographicDE,
    "TabulatedH": _models.TabulatedH,
}


class TabulatedW(CAMB):
    """Cobaya CAMB theory whose w(a) is supplied by a cosmoviability model."""

    model: str
    knobs: list
    n_a: int = 64
    a_min: float = 1e-3
    dark_energy_model: str = "ppf"
    cache_size: int = 512

    def initialize(self):
        name = getattr(self, "model", None)
        if name not in MODEL_REGISTRY:
            raise ValueError(
                "unknown model %r; known: %s" % (name, sorted(MODEL_REGISTRY)))
        self._model_cls = MODEL_REGISTRY[name]
        knobs = getattr(self, "knobs", None)
        if knobs is None:
            knobs = list(getattr(self._model_cls, "free_knobs", ()))
        self._knobs = list(knobs)
        self._cache = {}
        self._last_knobs = None
        super().initialize()

    # -- what Cobaya needs to know about the parameter list ----------------
    def get_can_support_params(self):
        """CAMB's own perturb-level params PLUS the model's knobs (e.g. `c`).

        Without this Cobaya refuses the whole model with "Could not find anything
        to use input parameter(s) {'c'}": a parameter nobody declares is dead,
        and the fit would silently have run at the model's default c.
        """
        base = list(super().get_can_support_params())
        return base + [k for k in getattr(self, "_knobs", ()) if k not in base]

    # -- cache invalidation: the knob must reach the cache key ---------------
    def _knob_values(self):
        try:
            return {k: float(self.provider.get_param(k)) for k in self._knobs}
        except Exception:                      # noqa: BLE001 - no provider yet
            return None

    def check_cache_and_compute(self, params_values_dict, dependency_params=None,
                                want_derived=False, cached=True):
        """Force a recompute whenever a model knob changes.

        TRAP, measured 2026-12-16: neither this theory's state cache nor its
        helper's (CambTransfers, which builds the CAMBparams) is keyed on the
        knobs, because Cobaya only caches on the params a component is assigned
        -- and `c` reaches us through the provider, not through
        `params_values_dict`. The result was a fit whose chi2 was *identical* at
        c=0.5, 1, 2 and 3 and an optimiser that walked to the prior edge chasing
        a surface that was flat by accident. Clearing both caches when the knob
        values move makes the cache honest again (and keeps it useful: within one
        knob value nothing is recomputed).
        """
        kv = self._knob_values()
        if kv is not None and kv != self._last_knobs:
            self._last_knobs = kv
            try:
                self._states.clear()
            except Exception:                  # noqa: BLE001
                pass
            for helper in (getattr(self, "_helpers", None) or {}).values():
                try:
                    helper._states.clear()     # noqa: SLF001 - cobaya's own cache
                except Exception:              # noqa: BLE001
                    pass
        return super().check_cache_and_compute(
            params_values_dict, dependency_params=dependency_params,
            want_derived=want_derived, cached=cached)

    # -- the one object this wrapper owns -----------------------------------
    def w_table(self, params_values_dict):
        """(a, w(a)) for this parameter point, from the model, on a fixed grid.

        Cached on the exact inputs: an MCMC re-proposes points and the ODE
        integration is the expensive part (~ms, pure Python). The cache key
        includes the densities, so a cached table can never be reused for a
        different Omega_m.
        """
        p = params_values_dict
        H0, ombh2, omch2 = float(p["H0"]), float(p["ombh2"]), float(p["omch2"])
        # Cobaya hands this theory only the params it believes feed CAMB, so a
        # model knob (e.g. `c`) is usually absent here and must be fetched from
        # the provider. Measured 2026-12-16: pvd keys were H0/mnu/ombh2/omch2/tau.
        knobs = {}
        for k in self._knobs:
            if k in p:
                knobs[k] = float(p[k])
            else:
                knobs[k] = float(self.provider.get_param(k))
        key = (tuple(round(knobs[k], 10) for k in self._knobs)
               + (round(H0, 8), round(ombh2, 8), round(omch2, 8)))
        hit = self._cache.get(key)
        if hit is not None:
            return hit

        kw = dict(knobs)
        kw["Omega_m"] = _theory.omega_m_of(H0, ombh2, omch2)
        kw["Omega_r"] = _theory.omega_r_of(H0, ombh2)
        model = self._model_cls(**kw)
        a, w = _theory.w_table_from_model(model, n=int(self.n_a),
                                          a_min=float(self.a_min))
        hit = (a, w)
        if len(self._cache) >= int(self.cache_size):
            self._cache.clear()
        self._cache[key] = hit
        return hit

    def set(self, params_values_dict, state):
        params = super().set(params_values_dict, state)
        if not params:
            return params                      # out-of-range point: 0 likelihood
        # Cobaya hands this theory only the params it thinks feed CAMB, so the
        # model's own knobs (e.g. `c`) arrive in state["params"] instead.
        merged = dict(state.get("params") or {})
        merged.update(params_values_dict)
        a, w = self.w_table(merged)
        params.set_dark_energy(use_tabulated_w=True, wde_a_array=a, wde_w_array=w,
                               dark_energy_model=self.dark_energy_model)
        return params


def theory_block(model="HolographicDE", knobs=None, **kw):
    """The `theory` block of a Cobaya info dict, for scripts that build one."""
    info = {"model": model}
    if knobs is not None:
        info["knobs"] = list(knobs)
    info.update(kw)
    return {"cosmoviability.cobaya_theory.TabulatedW": info}
