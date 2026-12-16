"""f*sigma8 growth-rate likelihood — the growth sector (criterion C6a).

WHY THIS EXISTS
    Every likelihood wired into this harness before now was *background-level*: SNe, BAO
    and the compressed CMB all measure geometry (H(z), distances, theta*). None of them
    sees how structure grows. `docs/CRITERIA.md` therefore carried C6 (perturbation
    sector) as **UNMENTIONED by design**, and that single row forced the whole report's
    verdict to `no_verdict_criterion_unmentioned`.

    An RSD measurement of f*sigma8(z) is the cheapest observable that touches it: it is a
    growth quantity, it is published, and CAMB already computes it on the run that produces
    the background. This module wires it, and since 2026-12-15 the criterion is split:
    **C6a** = this linear growth amplitude (measured here), **C6b** = C_l spectra, lensing
    and scale dependence (still UNMENTIONED, and still what forces the verdict). Measuring
    C6a does NOT close C6b -- see WHAT THIS DOES NOT DO.

THE MODEL SHAPE (and why the amplitude is free, not derived)
    f*sigma8(z) = sigma8(0) * f(z) * D(z)/D(0)
    CAMB gives f*sigma8(z) with its own amplitude, so the *shape* is
        g(z) = fsigma8_camb(z) / sigma8_camb(0)
    and the amplitude A = sigma8(0) is one free number that multiplies it. Because the
    prediction is exactly linear in A, A can be marginalised analytically with a flat prior
    -- the same algebra `fitkit.chi2_sn` uses for the SNe absolute magnitude:

        A_hat = sum(g*d/s^2) / sum(g^2/s^2)
        chi2_min = sum(d^2/s^2) - (sum(g*d/s^2))^2 / sum(g^2/s^2)

    That is exact, not an approximation, and it removes the classic failure where a sampler
    wanders along the A-dOmega_m ridge and reports wherever it stopped.

WHAT THIS DOES NOT DO -- stated here so no report can quietly forget it
    1. **No Alcock-Paczynski fiducial correction.** Each survey published f*sigma8 under its
       own fiducial cosmology; K&P18 Eq. 1.7 corrects for that and measure the correction at
       <=3% for z<1. We do not apply it. Our values are therefore the published ones, and any
       z>1 point carries up to that systematic unmodelled.
    2. **Diagonal errors only.** The 63 points are NOT independent -- overlapping samples and
       several independent analyses of the same survey (BOSS DR12 appears three times). The
       source paper has no full covariance either and reports that random 20% correlations do
       not change its qualitative conclusions. Diagonal chi2 therefore OVER-COUNTS
       information: our error bars on (Omega_m, sigma8) are optimistic, and the right reading
       is "which direction does the data pull", not "0.01 precision".
    3. **Linear growth only.** No f_R, no scale dependence, no massive-neutrino free
       streaming beyond what CAMB includes, no non-linear RSD modelling. This is a null-test
       needle, not an RSD analysis pipeline.
    4. **It does not close C6b.** The criterion is split (2026-12-15): C6a is the linear
       growth amplitude measured here; C6b is CMB lensing, the full C_l spectra and
       sigma8's own scale dependence, which remain UNMENTIONED. Do not upgrade C6b on the
       strength of this module.
"""

import csv
import math
import os

import numpy as np

DATA_DEFAULT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "data", "rsd", "kp2018_fsigma8.csv")

# Planck15/LambdaCDM, as tabulated in K&P18 Table I -- the point the tension is measured
# against. Quoted, not re-derived: a different Planck release is a different comparison.
PLANCK15 = {"omega_m": 0.3156, "sigma8": 0.831,
            "source": "K&P18 Table I (Planck15/LambdaCDM)"}


class RSDSample:
    """An f*sigma8 dataset: the published numbers plus where they came from."""

    def __init__(self, z, fsigma8, sigma, dataset=None, year=None, source=""):
        self.z = np.asarray(z, dtype=float)
        self.fsigma8 = np.asarray(fsigma8, dtype=float)
        self.sigma = np.asarray(sigma, dtype=float)
        self.dataset = list(dataset) if dataset is not None else [""] * len(self.z)
        self.year = np.asarray(year if year is not None else [0] * len(self.z),
                               dtype=int)
        self.source = source
        if not (len(self.z) == len(self.fsigma8) == len(self.sigma)):
            raise ValueError("z, fsigma8 and sigma must have equal length")
        if np.any(self.sigma <= 0):
            raise ValueError("every sigma must be positive")
        if np.any(np.diff(self.z) < 0):
            raise ValueError("dataset must be sorted by ascending z")

    def __len__(self):
        return len(self.z)

    def subset(self, mask):
        m = np.asarray(mask, dtype=bool)
        return RSDSample(self.z[m], self.fsigma8[m], self.sigma[m],
                         [d for d, k in zip(self.dataset, m) if k], self.year[m],
                         self.source)

    def by_publication(self, n=20):
        """Split into the n earliest / n most recently PUBLISHED points.

        This is the split that makes the dataset interesting: with the same data and the
        same likelihood, the tension with Planck15 collapses from ~5 sigma to <1 sigma when
        only the recent publications are used. Reproducing that collapse is the strongest
        available check that the dataset and the growth calculation are both right -- it is
        not a property one can get right by accident with misaligned arrays.
        """
        order = np.argsort(self.year, kind="stable")
        early = np.zeros(len(self), dtype=bool)
        late = np.zeros(len(self), dtype=bool)
        early[order[:n]] = True
        late[order[-n:]] = True
        return {"full": self, "early": self.subset(early), "late": self.subset(late)}

    def describe(self):
        yrs = self.year[self.year > 0]
        return {"n": len(self), "z_min": float(self.z.min()), "z_max": float(self.z.max()),
                "year_min": int(yrs.min()) if len(yrs) else None,
                "year_max": int(yrs.max()) if len(yrs) else None,
                "n_surveys": len(set(self.dataset)), "source": self.source}


def load_kp2018(path=None):
    """Load the committed Kazantzidis & Perivolaropoulos 2018 compilation (63 points).

    The CSV is machine-extracted from the paper's PDF (see scripts/extract_rsd_table.py);
    the header carries the source hash and the caveats. Rows are validated on load rather
    than trusted: a silent row-count change is how a dataset quietly becomes a different
    dataset.
    """
    path = path or DATA_DEFAULT
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.rstrip("\n"))
    reader = csv.DictReader(rows)
    z, v, s, ds, yr = [], [], [], [], []
    for r in reader:
        z.append(float(r["z"]))
        v.append(float(r["fsigma8"]))
        s.append(float(r["sigma"]))
        ds.append(r["dataset"].strip())
        yr.append(int(r["year"]))
    if len(z) != 63:
        raise ValueError("%s: expected 63 data points, found %d" % (path, len(z)))
    order = np.argsort(z, kind="stable")
    return RSDSample(np.array(z)[order], np.array(v)[order], np.array(s)[order],
                     [ds[i] for i in order], np.array(yr)[order],
                     source="Kazantzidis & Perivolaropoulos 2018, arXiv:1803.01337v4, "
                            "Table II (63 RSD points, 2006-2018)")


DESI_DEFAULT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                            "data", "rsd", "desi_dr1_fsigma8.csv")


def load_desi_dr1(path=None):
    """Load the six DESI DR1 full-shape f*sigma8 measurements (arXiv:2411.12021v5).

    Extracted from Appendix A of the paper's PDF by scripts/extract_desi_rsd_table.py
    (no retyping).  Two caveats, carried from the CSV header:
      * only the DIAGONAL of the published covariance is kept (bins are correlated);
      * the quoted number is the ShapeFit-compressed f*sigma8 (s8 convention, paper
        Eq. 4.10), which Table 9 notes carries the m-correction factor.
    A modern anchor for the growth SHAPE; not a drop-in sigma8-normalised compilation.
    """
    path = path or DESI_DEFAULT
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            rows.append(line.rstrip())
    reader = csv.DictReader(rows)
    tr, z, v, s = [], [], [], []
    for r in reader:
        tr.append(r["tracer"].strip())
        z.append(float(r["z_eff"]))
        v.append(float(r["fsigma8"]))
        s.append(float(r["sigma"]))
    if len(z) != 6:
        raise ValueError("%s: expected 6 DESI DR1 bins, found %d" % (path, len(z)))
    order = np.argsort(z, kind="stable")
    return RSDSample(np.array(z)[order], np.array(v)[order], np.array(s)[order],
                     [tr[i] for i in order], np.array([2024] * len(z)),
                     source="DESI 2024 V (DR1 full-shape), arXiv:2411.12021v5, "
                            "Appendix A ShapeFit+BAO datavector (6 bins, diagonal errors)")


def growth_shape(background, z):
    """g(z) = f(z) D(z)/D(0) -- the sigma8-independent shape of f*sigma8(z).

    `background` must have been built with these redshifts in its growth axis
    (`theory.lcdm_growth(..., growth_zs=z)` etc.).
    """
    z = np.asarray(z, dtype=float)
    fs8 = np.array([background.fsigma8(float(zz)) for zz in z])
    s8_0 = background.sigma8(0.0)
    if not (s8_0 > 0):
        raise ValueError("sigma8(0) must be positive")
    return fs8 / s8_0


def chi2_rsd(background, sample, sigma8=None):
    """chi2 of f*sigma8. Returns (chi2, A_used) with A = sigma8(0).

    sigma8=None marginalises A analytically over a flat prior (exact: the model is linear
    in A). Passing sigma8 fixes it (use this for the Planck15 prediction row).
    """
    g = growth_shape(background, sample.z)
    d = sample.fsigma8
    s2 = sample.sigma ** 2
    if sigma8 is not None:
        r = d - float(sigma8) * g
        return float(np.sum(r * r / s2)), float(sigma8)
    S_dd = float(np.sum(d * d / s2))
    S_dg = float(np.sum(d * g / s2))
    S_gg = float(np.sum(g * g / s2))
    if S_gg <= 0:
        raise ValueError("degenerate: growth shape has no weight")
    A = S_dg / S_gg
    return S_dd - S_dg * S_dg / S_gg, A


def mahalanobis(p1, c1, p2):
    """sqrt(delta^T C^-1 delta) -- distance in units of the fitted 1-sigma covariance.

    This is the analogue of K&P18's "sigma-distance between the best-fit contours and the
    Planck15 point". It is NOT numerically identical to their definition (they read the
    distance off 1-4 sigma contour levels), so reports must show both numbers and say so.
    """
    d = np.asarray(p1, dtype=float) - np.asarray(p2, dtype=float)
    return float(math.sqrt(max(d @ np.linalg.inv(np.asarray(c1, dtype=float)) @ d, 0.0)))


def ratio_lcdm_from_omega_m(Omega_m, H0=67.4, ombh2=0.02237, mnu_h2=0.00064):
    """omch2 that realises a requested Omega_m at fixed H0 and ombh2 (flat LambdaCDM)."""
    h2 = (H0 / 100.0) ** 2
    omch2 = Omega_m * h2 - ombh2 - mnu_h2
    if omch2 <= 0:
        raise ValueError("Omega_m=%.4f is not reachable at H0=%.2f" % (Omega_m, H0))
    return omch2
