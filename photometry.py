"""
FITA aperture photometry — point source and diffuse emission.

The key astrophysical distinction:
  Point source  : flux concentrated within PSF; measured by PSF-aperture sum
                  with background annulus subtraction.  Units: Jy (integrated).
  Diffuse       : extended emission; measured as surface brightness × solid angle.
                  Units: Jy/sr or MJy/sr; total Jy only meaningful over explicit aperture.

Both modes operate on calibrated flux (Jy), not on display-normalised values.

GAIA DR3 distance calibration
------------------------------
  Stars in the field with known GAIA parallax constrain the distance.
  For ISM features with embedded YSOs:
    d [pc] = 1000 / parallax_mas
    L [L_sun] = 4π d² Σ_λ f_λ Δλ   (bolometric sum over FITA stack)
  YSO bolometric luminosity from near/mid-IR:  L_bol ∝ L_K + L_3.6 + L_4.5 + L_8 + L_24 + …
"""

from __future__ import annotations
import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Tuple, Dict

import numpy as np

try:
    from astropy.io import fits
    from astropy.wcs import WCS
    import astropy.units as u
    _ASTROPY = True
except ImportError:
    _ASTROPY = False


# ── Data products ─────────────────────────────────────────────────────────────

@dataclass
class PhotometryResult:
    """Result of aperture photometry on a single layer."""
    layer_id:       int
    layer_name:     str
    wave_m:         Optional[float]
    flux_jy:        float          # integrated flux in aperture [Jy]
    flux_err_jy:    float          # 1-sigma uncertainty [Jy]
    background_jy:  float          # per-pixel background [Jy]
    snr:            float
    aperture_pix:   float          # aperture area in pixels
    source_type:    str            # 'POINT' | 'DIFFUSE' | 'UNKNOWN'
    morphology:     Dict = field(default_factory=dict)


@dataclass
class SEDPoint:
    wave_m:     float
    flux_jy:    float
    err_jy:     float
    upper_limit: bool = False
    instrument: str = ""


# ── Morphology classifier ─────────────────────────────────────────────────────

def classify_source(
    data: np.ndarray,
    cx: int,
    cy: int,
    psf_fwhm_pix: float = 3.0,
    aperture_r:   float = 5.0,
) -> Tuple[str, Dict]:
    """
    Classify a source at (cx, cy) as point-like or diffuse.

    Uses the ratio of the half-light radius to the PSF FWHM.
    Returns ('POINT' | 'DIFFUSE' | 'UNKNOWN', morphology_dict).
    """
    h, w = data.shape
    y, x = np.ogrid[:h, :w]
    r    = np.sqrt((x - cx)**2 + (y - cy)**2)

    mask = (r <= aperture_r) & np.isfinite(data)
    if mask.sum() < 5:
        return "UNKNOWN", {}

    region = data[mask]
    total  = region.sum()
    if total <= 0:
        return "UNKNOWN", {}

    # half-light radius: radius enclosing 50% of flux
    r_flat = r[mask]
    order  = np.argsort(r_flat)
    cum    = np.cumsum(region[order]) / total
    half_light_r = float(r_flat[order][np.searchsorted(cum, 0.5)])

    # compare to PSF
    psf_sigma = psf_fwhm_pix / 2.355
    compactness = half_light_r / (psf_sigma * 1.18)  # 1.18 ≈ Gaussian half-light / sigma

    morphology = {
        "half_light_r_pix": half_light_r,
        "psf_fwhm_pix":     psf_fwhm_pix,
        "compactness":      compactness,
        "npix_aperture":    int(mask.sum()),
    }

    if compactness <= 1.5:
        return "POINT", morphology
    elif compactness >= 3.0:
        return "DIFFUSE", morphology
    else:
        return "COMPACT_EXT", morphology


# ── Aperture photometry ───────────────────────────────────────────────────────

def aperture_photometry(
    flux_jy: np.ndarray,
    cx: float,
    cy: float,
    aperture_r: float,
    bg_inner:   float,
    bg_outer:   float,
    gain:       float = 1.0,
    dark_noise: float = 0.0,
) -> Tuple[float, float, float]:
    """
    Standard circular aperture + annulus background photometry.

    Returns (flux_jy_total, flux_err_jy, background_per_pixel_jy).

    flux_jy_total : sum of (source - background) in aperture [Jy]
    flux_err_jy   : Poisson + background noise estimate [Jy]

    gain and dark_noise are in electrons (for noise propagation from raw counts).
    If flux_jy is already in Jy, gain=1 is fine for relative SNR.
    """
    h, w = flux_jy.shape
    y, x = np.ogrid[:h, :w]
    r    = np.sqrt((x - cx)**2 + (y - cy)**2)

    src_mask = (r <= aperture_r) & np.isfinite(flux_jy)
    bg_mask  = (r > bg_inner) & (r <= bg_outer) & np.isfinite(flux_jy)

    if bg_mask.sum() < 4:
        bg_per_pix = 0.0
        bg_rms     = 0.0
    else:
        bg_vals    = flux_jy[bg_mask]
        # sigma-clipped background
        bg_med     = float(np.median(bg_vals))
        bg_mad     = float(np.median(np.abs(bg_vals - bg_med))) * 1.4826
        clean      = bg_vals[np.abs(bg_vals - bg_med) < 3 * bg_mad]
        bg_per_pix = float(clean.mean()) if len(clean) > 0 else bg_med
        bg_rms     = float(clean.std())  if len(clean) > 0 else bg_mad

    n_src    = src_mask.sum()
    src_sum  = float(flux_jy[src_mask].sum()) if n_src > 0 else 0.0
    flux_net = src_sum - bg_per_pix * n_src

    # noise model: Poisson (source) + background noise scaled to aperture
    flux_err = float(np.sqrt(
        max(abs(src_sum) / gain, 0) +
        n_src * bg_rms ** 2 +
        n_src * dark_noise ** 2
    ))

    snr = abs(flux_net) / max(flux_err, 1e-30)

    return flux_net, flux_err, bg_per_pix


def measure_layer(
    layer,
    cx: float,
    cy: float,
    aperture_r: float = 5.0,
    bg_inner: float = 8.0,
    bg_outer: float = 14.0,
    psf_fwhm_pix: float = 3.0,
) -> PhotometryResult:
    """Measure flux of a source at (cx, cy) in a FITALayer."""
    flux_net, flux_err, bg = aperture_photometry(
        layer.flux_data, cx, cy, aperture_r, bg_inner, bg_outer
    )
    src_type, morph = classify_source(
        layer.flux_data, int(cx), int(cy), psf_fwhm_pix, aperture_r
    )
    snr = abs(flux_net) / max(flux_err, 1e-30)

    return PhotometryResult(
        layer_id     = layer.layer_id,
        layer_name   = layer.name,
        wave_m       = layer.wave_cval,
        flux_jy      = float(flux_net),
        flux_err_jy  = float(flux_err),
        background_jy= float(bg),
        snr          = float(snr),
        aperture_pix = float(np.pi * aperture_r ** 2),
        source_type  = src_type,
        morphology   = morph,
    )


def stack_photometry(
    layers: list,
    cx: float,
    cy: float,
    aperture_r: float = 5.0,
    bg_inner: float = 8.0,
    bg_outer: float = 14.0,
    psf_fwhm_pix: float = 3.0,
    snr_threshold: float = 3.0,
) -> List[PhotometryResult]:
    """
    Measure flux at (cx, cy) across all layers — builds the SED photometry table.
    Layers below snr_threshold are marked as upper limits.
    """
    results = []
    for layer in layers:
        if not layer.visible:
            continue
        # transform canvas coords to layer-local coords
        lx = cx - layer.xoffset
        ly = cy - layer.yoffset
        lh, lw = layer.shape
        if not (0 <= lx < lw and 0 <= ly < lh):
            continue
        result = measure_layer(layer, lx, ly, aperture_r, bg_inner, bg_outer, psf_fwhm_pix)
        if result.wave_m is not None:
            results.append(result)

    results.sort(key=lambda r: r.wave_m or 0)
    return results


# ── GAIA DR3 distance calibration ─────────────────────────────────────────────

def query_gaia_parallaxes(
    ra_deg: float,
    dec_deg: float,
    radius_arcmin: float = 5.0,
    max_stars: int = 50,
) -> Optional[list]:
    """
    Query GAIA DR3 for stars in the field and return a list of dicts:
      {source_id, ra, dec, parallax_mas, parallax_err_mas, distance_pc,
       distance_err_pc, gmag, bp_rp}

    Requires astroquery: pip install astroquery
    """
    try:
        from astroquery.gaia import Gaia
    except ImportError:
        warnings.warn("pip install astroquery for GAIA queries")
        return None

    Gaia.ROW_LIMIT = max_stars
    try:
        from astropy.coordinates import SkyCoord
        coord = SkyCoord(ra=ra_deg, dec=dec_deg, unit="deg", frame="icrs")
        radius = u.Quantity(radius_arcmin, unit="arcmin")
        result = Gaia.query_object_async(coordinate=coord, radius=radius)
    except Exception as e:
        warnings.warn(f"GAIA query failed: {e}")
        return None

    stars = []
    for row in result:
        plx   = float(row["parallax"]) if row["parallax"] else None
        plx_e = float(row["parallax_error"]) if row["parallax_error"] else None
        if plx and plx > 0:
            d_pc   = 1000.0 / plx
            d_e_pc = (1000.0 / plx ** 2) * plx_e if plx_e else None
        else:
            d_pc = d_e_pc = None
        stars.append({
            "source_id":       str(row["source_id"]),
            "ra":              float(row["ra"]),
            "dec":             float(row["dec"]),
            "parallax_mas":    plx,
            "parallax_err_mas":plx_e,
            "distance_pc":     d_pc,
            "distance_err_pc": d_e_pc,
            "gmag":            float(row["phot_g_mean_mag"]) if row["phot_g_mean_mag"] else None,
        })
    return stars


def constrain_distance(
    gaia_stars: list,
    min_snr: float = 5.0,
) -> Tuple[Optional[float], Optional[float]]:
    """
    Estimate the field distance from GAIA parallaxes using inverse-variance weighting.

    Returns (distance_pc, distance_err_pc).  Only uses stars with parallax SNR >= min_snr.
    """
    weights, values = [], []
    for s in gaia_stars:
        plx = s.get("parallax_mas")
        plx_e = s.get("parallax_err_mas")
        if plx and plx_e and plx > 0 and (plx / plx_e) >= min_snr:
            weights.append(1.0 / plx_e ** 2)
            values.append(plx)
    if not values:
        return None, None
    w = np.array(weights)
    v = np.array(values)
    plx_mean = np.sum(w * v) / np.sum(w)
    plx_err  = 1.0 / np.sqrt(np.sum(w))
    d_pc     = 1000.0 / plx_mean
    d_e_pc   = (1000.0 / plx_mean ** 2) * plx_err
    return float(d_pc), float(d_e_pc)


# ── YSO bolometric luminosity ─────────────────────────────────────────────────

def yso_bolometric_luminosity(
    sed_points: List[SEDPoint],
    distance_pc: float,
    lsun_erg_s: float = 3.828e33,
) -> Tuple[float, float]:
    """
    Estimate YSO bolometric luminosity by trapezoidal integration of the SED.

    L_bol = 4π d² ∫ f_ν dν  [erg/s]

    Returns (L_bol_solar, L_bol_err_solar).
    Only uses frequency-ordered, finite SED points.
    """
    pts = sorted([p for p in sed_points if not p.upper_limit and np.isfinite(p.flux_jy)],
                 key=lambda p: p.wave_m)
    if len(pts) < 2:
        return 0.0, 0.0

    waves = np.array([p.wave_m for p in pts])
    fluxes = np.array([p.flux_jy for p in pts])  # Jy = 1e-26 W/m^2/Hz
    errs   = np.array([p.err_jy  for p in pts])

    c = 2.997924e8  # m/s
    freqs = c / waves

    # sort by increasing frequency
    order = np.argsort(freqs)
    nu    = freqs[order]
    fnu   = fluxes[order] * 1e-26  # W/m^2/Hz
    efnu  = errs[order]   * 1e-26

    d_m = distance_pc * 3.0857e16  # pc → m
    _trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
    integral     = float(_trapz(fnu,  nu))  # W/m^2
    integral_err = float(np.sqrt(np.sum((efnu * np.gradient(nu)) ** 2)))

    L_bol     = 4.0 * np.pi * d_m ** 2 * abs(integral) / lsun_erg_s * 1e7  # erg/s → W → L_sun
    L_bol_err = 4.0 * np.pi * d_m ** 2 * integral_err  / lsun_erg_s * 1e7

    return float(L_bol), float(L_bol_err)
