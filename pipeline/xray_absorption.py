"""
uranodyne.pipeline.xray_absorption — soft X-ray absorption estimator (scaffold).

Goal (per the ratified two-stage design):

  Stage 1  SHADOW MODEL
    Convert two independent extinction columns — Dobashi dark-cloud A_V and the
    2MASS-derived A_V — into hydrogen columns N_H, push them through the ROSAT
    R1/R2 photoelectric optical depth, and predict the transmitted soft-X-ray
    diffuse background.  Compared against the observed RASS diffuse, the residual
    is the X-ray "shadow" cast by the cloud.

  Stage 2  POINT-ANCHORED EMPIRICAL TRIANGULATION
    Regress the observed shadow against the predicted transmission, anchored on
    lines of sight with an independently MEASURED N_H (X-ray point sources, stars
    with spectroscopic A_V).  The regression reconciles the two A_V estimators and
    the physical model into one multi-wavelength absorption map, and — per PACI —
    promotes the SCOUTED coarse field to ANCHORED where a point confirms it.

STATUS: physics constants and the Stage-1 forward model are implemented and
correct; the Stage-2 regression is a working linear scaffold; the full
foreground/background emission separation (LHB vs Galactic halo vs extragalactic)
is left as a documented hook.  This is the "engine-only-for-now" contract: it runs
on real absorption_inputs() layers and returns sensible arrays, but the emission
decomposition should be reviewed before scientific use.

Consumes: uranodyne.pipeline.local_survey.absorption_inputs(glon, glat, size).
"""

from __future__ import annotations
import warnings
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

from fita.layer import FITALayer
from . import paci

# ── physical constants ─────────────────────────────────────────────────────────
# Gas-to-extinction: N_H = R_HAV * A_V  [cm^-2 / mag].  Guver & Ozel 2009.
R_HAV_GUVER_OZEL = 2.21e21
R_HAV_BOHLIN     = 1.87e21          # Bohlin+1978 for R_V=3.1 (alternative)

# ROSAT diffuse soft bands (keV).
ROSAT_BANDS = {"R1": (0.11, 0.284), "R2": (0.14, 0.284)}

# Morrison & McCammon (1983) photoelectric cross-section polynomial coefficients
# for the 0.100-0.284 keV interval: sigma(E)*E^3 = c0 + c1*E + c2*E^2  [1e-24 cm^2].
_MM_C = {"c0": 17.3, "c1": 608.1, "c2": -2150.0}


# ── Stage 1 forward model ───────────────────────────────────────────────────
def av_to_nh(av: np.ndarray, ratio: float = R_HAV_GUVER_OZEL) -> np.ndarray:
    """Hydrogen column N_H [cm^-2] from visual extinction A_V [mag]."""
    return np.asarray(av, dtype=np.float64) * ratio


def photoelectric_sigma(E_keV: float) -> float:
    """Morrison & McCammon (1983) ISM photoelectric cross-section per H [cm^2].

    Valid here for the 0.100-0.284 keV range that covers ROSAT R1/R2.
    """
    c = _MM_C
    sig_e3 = c["c0"] + c["c1"] * E_keV + c["c2"] * E_keV ** 2   # x1e-24, times E^3
    return (sig_e3 * 1e-24) / (E_keV ** 3)


def band_sigma(band: str, n: int = 21) -> float:
    """Band-averaged photoelectric cross-section [cm^2] over a ROSAT band."""
    lo, hi = ROSAT_BANDS[band.upper()]
    E = np.linspace(lo, hi, n)
    return float(np.mean([photoelectric_sigma(e) for e in E]))


def predict_transmission(nh: np.ndarray, band: str = "R1") -> np.ndarray:
    """Soft-X-ray transmission exp(-sigma * N_H) through a column N_H."""
    sigma = band_sigma(band)
    return np.exp(-sigma * np.asarray(nh, dtype=np.float64))


def shadow_depth(observed: np.ndarray, unabsorbed_ref: float) -> np.ndarray:
    """Fractional shadow 1 - I_obs/I_ref against an unabsorbed reference level.

    unabsorbed_ref is the diffuse level in a low-column window (the CAP prior for
    the intrinsic background); pass e.g. a high percentile of the observed field.
    """
    ref = float(unabsorbed_ref) if unabsorbed_ref else np.nan
    return 1.0 - np.asarray(observed, dtype=np.float64) / ref


# ── Stage 2: point-anchored triangulation ───────────────────────────────────
@dataclass
class PointAnchor:
    """A line of sight with an independently MEASURED N_H (the CAP anchor)."""
    px: int
    py: int
    nh_measured: float                 # cm^-2
    citation: str = ""
    nh_sigma: Optional[float] = None


@dataclass
class AbsorptionResult:
    nh_consensus: np.ndarray           # cm^-2, reconciled column
    transmission: np.ndarray           # predicted soft-X-ray transmission
    shadow_obs: np.ndarray             # observed fractional shadow
    regression: Dict[str, float]       # slope, intercept, r, n_anchors
    anchor_class: str = paci.SCOUTED


class MultiWavelengthAbsorptionModel:
    """Reconcile Dobashi + 2MASS A_V with the ROSAT shadow into one N_H field.

    Usage:
        model = MultiWavelengthAbsorptionModel(band="R1")
        result = model.run(inputs)          # inputs from local_survey.absorption_inputs
    """

    def __init__(self, band: str = "R1", ratio: float = R_HAV_GUVER_OZEL,
                 w_dobashi: float = 0.5):
        self.band = band
        self.ratio = ratio
        self.w_dobashi = float(np.clip(w_dobashi, 0, 1))

    def consensus_nh(self, av_dobashi: np.ndarray, av_2mass: np.ndarray) -> np.ndarray:
        """Weighted mean of the two A_V estimators, converted to N_H.

        Where one estimator is NaN the other is used; the weight is the Dobashi
        fraction (default 0.5).  This is the CAP prior column for the field.
        """
        a = np.asarray(av_dobashi, dtype=np.float64)
        b = np.asarray(av_2mass, dtype=np.float64)
        wa = np.where(np.isfinite(a), self.w_dobashi, 0.0)
        wb = np.where(np.isfinite(b), 1.0 - self.w_dobashi, 0.0)
        num = np.nan_to_num(a) * wa + np.nan_to_num(b) * wb
        den = wa + wb
        av = np.where(den > 0, num / np.where(den > 0, den, 1), np.nan)
        return av_to_nh(av, self.ratio)

    def triangulate(self, shadow_obs: np.ndarray, transmission: np.ndarray,
                    anchors: Optional[List[PointAnchor]] = None) -> Dict[str, float]:
        """Regress observed shadow on predicted absorption (1 - transmission).

        With point anchors the regression is constrained toward the MEASURED N_H
        lines of sight (their predicted 1-T is trusted); without anchors it is an
        ordinary least-squares fit over all finite pixels.  Returns fit stats.
        """
        pred = (1.0 - np.asarray(transmission)).ravel()
        obs = np.asarray(shadow_obs, dtype=np.float64).ravel()
        m = np.isfinite(pred) & np.isfinite(obs)
        if anchors:
            # up-weight anchor pixels by replicating them in the design matrix
            ap = [1.0 - float(np.exp(-band_sigma(self.band) * a.nh_measured))
                  for a in anchors]
            ao = [obs.reshape(shadow_obs.shape)[a.py, a.px] for a in anchors]  # noqa
            pred = np.concatenate([pred[m], np.repeat(ap, 10)])
            obs = np.concatenate([obs[m], np.repeat(ao, 10)])
        else:
            pred, obs = pred[m], obs[m]
        if pred.size < 2:
            return {"slope": np.nan, "intercept": np.nan, "r": np.nan, "n_anchors": 0}
        slope, intercept = np.polyfit(pred, obs, 1)
        r = float(np.corrcoef(pred, obs)[0, 1])
        return {"slope": float(slope), "intercept": float(intercept),
                "r": r, "n_anchors": len(anchors or [])}


    def separate_emission(self, rosat_r1, rosat_r2):
        """HOOK (not implemented): decompose the diffuse into foreground (Local Hot
        Bubble, unabsorbed) and background (halo + extragalactic, absorbed).

        A physically correct shadow needs I_obs = I_fg + I_bg * exp(-tau); solving
        for I_fg/I_bg per sightline requires the R1/R2 hardness ratio and a halo
        template.  Until this is built, run() treats a high percentile of the field
        as the unabsorbed reference (a CAP prior), which biases deep-shadow regions.
        """
        raise NotImplementedError(
            "foreground/background emission separation pending — see docstring")

    def run(self, inputs: Dict[str, FITALayer],
            anchors: Optional[List[PointAnchor]] = None,
            ref_percentile: float = 90.0) -> AbsorptionResult:
        """Full Stage-1 + Stage-2 pass over co-registered absorption_inputs layers."""
        av_d = inputs["dobashi_av"].flux_data if inputs.get("dobashi_av") else None
        av_t = inputs["twomass_av"].flux_data if inputs.get("twomass_av") else None
        if av_d is None and av_t is None:
            raise ValueError("need at least one A_V layer (dobashi_av / twomass_av)")
        if av_d is None: av_d = np.full_like(av_t, np.nan)
        if av_t is None: av_t = np.full_like(av_d, np.nan)

        nh = self.consensus_nh(av_d, av_t)
        trans = predict_transmission(nh, self.band)

        rosat = inputs.get("rosat_%s" % self.band.lower())
        if rosat is None:
            raise ValueError(f"missing rosat_{self.band.lower()} layer")
        obs = rosat.flux_data.astype(np.float64)
        ref = np.nanpercentile(obs, ref_percentile)
        shadow = shadow_depth(obs, ref)

        reg = self.triangulate(shadow, trans, anchors)
        anchor_class = paci.ANCHORED if (anchors and reg["n_anchors"] > 0) else paci.SCOUTED
        return AbsorptionResult(nh, trans, shadow, reg, anchor_class)

    def run_multiphase(self, inputs: Dict[str, FITALayer],
                       d_source_pc: Optional[float] = None,
                       anchors: Optional[List[PointAnchor]] = None,
                       ref_percentile: float = 90.0) -> AbsorptionResult:
        """Shadow solve with an Edenhofer FOREGROUND column as the absorber, cross-
        checked against an independent N(HI)+2N(H2) gas total (HI4PI + CO).

        Co-registered 2-D FITALayers in `inputs` (missing keys are skipped):
          'edenhofer_fg' : foreground N_H to the source distance  [cm^-2]  (absorber)
          'hi_whi'       : HI  W_HI [K km/s]  -> N(HI)
          'co_wco'       : CO  W_CO [K km/s]  -> 2 N(H2)
          'rosat_r1'/'r2': ROSAT diffuse band
          'dobashi_av','twomass_av' : 2-D A_V fallback if no Edenhofer foreground
        regression['gas_dust_ratio'] is the median (gas total)/(dust foreground)
        consistency diagnostic; Anchor Class is ANCHORED only if the source sits
        inside the Edenhofer-constrained volume (<=1.25 kpc) or a point confirms it.
        """
        fg = inputs.get("edenhofer_fg")
        if fg is not None:
            nh_fg = fg.flux_data.astype(np.float64)
            anchor = (paci.ANCHORED if (d_source_pc is None or d_source_pc <= 1250.0)
                      else paci.SCOUTED)
        else:
            av_d = inputs["dobashi_av"].flux_data if inputs.get("dobashi_av") else None
            av_t = inputs["twomass_av"].flux_data if inputs.get("twomass_av") else None
            if av_d is None and av_t is None:
                raise ValueError("need edenhofer_fg or a 2-D A_V layer")
            if av_d is None: av_d = np.full_like(av_t, np.nan)
            if av_t is None: av_t = np.full_like(av_d, np.nan)
            nh_fg = self.consensus_nh(av_d, av_t); anchor = paci.SCOUTED

        whi = inputs["hi_whi"].flux_data if inputs.get("hi_whi") else None
        wco = inputs["co_wco"].flux_data if inputs.get("co_wco") else None
        gas = total_gas_nh(whi, wco)

        rosat = inputs.get("rosat_%s" % self.band.lower())
        if rosat is None:
            raise ValueError(f"missing rosat_{self.band.lower()} layer")
        obs = rosat.flux_data.astype(np.float64)
        ref = np.nanpercentile(obs, ref_percentile)
        shadow = shadow_depth(obs, ref)
        trans = predict_transmission(nh_fg, self.band)
        reg = self.triangulate(shadow, trans, anchors)
        if np.ndim(gas):
            with np.errstate(invalid="ignore", divide="ignore"):
                reg["gas_dust_ratio"] = float(
                    np.nanmedian(gas / np.where(nh_fg > 0, nh_fg, np.nan)))
        if anchors and reg["n_anchors"] > 0 and anchor == paci.SCOUTED:
            anchor = paci.ANCHORED
        return AbsorptionResult(nh_fg, trans, shadow, reg, anchor)

    def to_layer(self, result: AbsorptionResult, wcs=None,
                 name: str = "NH_absorption") -> FITALayer:
        """Wrap the reconciled N_H field as a PACI-tagged FITALayer."""
        layer = FITALayer.from_array(result.nh_consensus.astype(np.float32),
                                     name=name, stretch_mode="asinh", wcs=wcs)
        layer.extra_header["BUNIT"] = "cm-2"
        layer.extra_header["XRAYBAND"] = self.band
        layer.extra_header["REGSLOPE"] = result.regression.get("slope", np.nan)
        layer.extra_header["REGCORR"] = result.regression.get("r", np.nan)
        cit = (f"Guver&Ozel2009 N_H/A_V; Morrison&McCammon1983 sigma(E); "
               f"Dobashi2011+2MASS A_V; Snowden1997 RASS {self.band}")
        paci.tag_layer(layer, paci.Provenance(cit, "MAP", result.anchor_class, "MAP"))
        return layer


# ── multi-phase gas columns (folded in with CO + HI) ────────────────────────
X_CO_BOLATTO = 2.0e20      # cm^-2 / (K km/s), Bolatto, Wolfire & Leroy 2013 (Galactic)
NHI_PER_WHI  = 1.823e18    # cm^-2 / (K km/s), optically-thin 21-cm HI


def co_to_nh2(wco, x_co: float = X_CO_BOLATTO):
    """Molecular hydrogen column N(H2) [cm^-2] from integrated CO W_CO [K km/s]."""
    return np.asarray(wco, dtype=np.float64) * x_co


def co_to_nh(wco, x_co: float = X_CO_BOLATTO):
    """Hydrogen-nucleus column locked in molecules: N_H = 2 N(H2)."""
    return 2.0 * co_to_nh2(wco, x_co)


def hi_to_nh(whi):
    """Atomic hydrogen column N(HI) [cm^-2] from integrated HI W_HI [K km/s]."""
    return np.asarray(whi, dtype=np.float64) * NHI_PER_WHI


def total_gas_nh(w_hi=None, w_co=None, x_co: float = X_CO_BOLATTO):
    """Independent total hydrogen column N_H = N(HI) + 2 N(H2) from HI4PI + CO."""
    tot = 0.0
    if w_hi is not None:
        tot = tot + hi_to_nh(w_hi)
    if w_co is not None:
        tot = tot + co_to_nh(w_co, x_co)
    return tot


# ── CAP spatial posterior: ordinary kriging with a data-derived length ──────
def empirical_correlation_length(xy: np.ndarray, values: np.ndarray) -> Optional[float]:
    """Estimate the correlation length (pixels) from the anchor semivariogram.

    Returns the lag at which the empirical semivariance first reaches 1 - 1/e of the
    sill (the exponential-model e-folding), or the median pair separation / 2 as a
    robust fallback.  None if too few anchors to estimate.
    """
    n = len(values)
    if n < 4:
        return None
    d, g = [], []
    for i in range(n):
        for j in range(i + 1, n):
            d.append(np.hypot(*(xy[i] - xy[j])))
            g.append(0.5 * (values[i] - values[j]) ** 2)
    d = np.asarray(d); g = np.asarray(g)
    sill = float(np.var(values)) or 1.0
    order = np.argsort(d)
    d, g = d[order], g[order]
    cross = np.where(g >= 0.63 * sill)[0]
    if cross.size:
        return float(d[cross[0]]) or float(np.median(d) / 2.0)
    return float(np.median(d) / 2.0)


def krige_anchors(xy: np.ndarray, values: np.ndarray, shape: Tuple[int, int],
                  corr_length: Optional[float] = None, nugget: float = 1e-6,
                  sill: Optional[float] = None) -> Tuple[np.ndarray, np.ndarray]:
    """Ordinary kriging of anchor point values over a 2-D grid — the CAP posterior.

    Propagates high-resolution MEASURED anchors across the coarse field with an
    exponential covariance whose length is data-derived (empirical_correlation_length).
    Returns (mean_field, variance_field), both shape=shape; the variance is the honest
    kriging error that feeds the PACI Uncertainty leg and rises away from anchors.
    """
    xy = np.asarray(xy, float); values = np.asarray(values, float)
    n = len(values)
    ny, nx = shape
    if corr_length is None:
        corr_length = empirical_correlation_length(xy, values) or (min(ny, nx) / 4.0)
    if sill is None:
        sill = float(np.var(values)) or 1.0
    L = max(float(corr_length), 1e-6)

    Da = np.hypot(xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1])
    K = sill * np.exp(-Da / L)
    A = np.ones((n + 1, n + 1)); A[:n, :n] = K + nugget * np.eye(n); A[n, n] = 0.0
    Ainv = np.linalg.pinv(A)

    yy, xx = np.mgrid[0:ny, 0:nx]
    P = np.stack([xx.ravel(), yy.ravel()], axis=1).astype(float)
    Dp = np.hypot(P[:, None, 0] - xy[None, :, 0], P[:, None, 1] - xy[None, :, 1])
    kp = sill * np.exp(-Dp / L)                          # (npix, n)
    rhs = np.concatenate([kp, np.ones((kp.shape[0], 1))], axis=1).T  # (n+1, npix)
    W = Ainv @ rhs                                       # (n+1, npix)
    est = W[:n].T @ values
    var = sill - np.sum(W * rhs, axis=0)
    return est.reshape(ny, nx), np.clip(var, 0, None).reshape(ny, nx)
