"""
URANODYNE / IrenBLink — epoch differencing, proper-motion detection,
and ISM dynamics characterization.

The blink comparison is the core IrenBLink science engine:
  DSS1 (epoch ~1955) vs DSS2 (epoch ~1993) = 38-year baseline
  DSS2 (epoch ~1993) vs 2MASS (epoch ~1999) =  6-year baseline
  DSS2 (epoch ~1993) vs WISE  (epoch ~2010) = 17-year baseline

Proper-motion detection
-----------------------
For a star moving at μ arcsec/yr over Δt years, the displacement is
  Δθ = μ × Δt  arcsec
For Barnard's Star (10.3"/yr) over 38 years: Δθ = 391 arcsec = 230 pix at DSS1 scale.
For a typical nearby M dwarf (0.3"/yr):       Δθ = 11.4 arcsec =  6.7 pix — detectable.
Limiting proper motion at 1-pixel (1.7 arcsec) over 38 yr: μ_lim ≈ 45 mas/yr.

ISM dynamics
------------
HII region expansion, bow shocks, and runaway star bow waves can show
measurable displacement over multi-decade baselines.  The residual image
(epoch B - epoch A) highlights: moving sources (bipolar ± residuals),
variable sources (monopolar residuals), and artefacts (plate-edge patterns).

Outputs
-------
  - Difference image array (float32)
  - Proper-motion catalogue (astropy Table)
  - Residual significance map (sigma units)
  - IrenBLink animated blink FITS cube (time axis = epoch)

Requires: pip install photutils scipy astropy
"""

from __future__ import annotations
import warnings
from dataclasses import dataclass, field
from typing import List, Optional, Tuple, Dict

import numpy as np

try:
    from astropy.table import Table
    from astropy.wcs import WCS
    import astropy.units as u
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

from fita.layer import FITALayer


# ── Epoch-sorted layer pair ───────────────────────────────────────────────────

def sort_by_epoch(layers: List[FITALayer]) -> List[FITALayer]:
    """Sort FITALayers by their EPOCH header keyword (MJD)."""
    def _epoch(l):
        return float(l.extra_header.get("EPOCH", l.wave_cval or 0))
    return sorted(layers, key=_epoch)


def epoch_pairs(
    layers: List[FITALayer],
    same_channel: bool = True,
) -> List[Tuple[FITALayer, FITALayer]]:
    """
    Build (earlier, later) epoch pairs from a list of layers.

    If same_channel=True, only pair layers with matching IRENBCHAN header
    (e.g., DSS1_RED with DSS2_RED).  If False, pair all consecutive epochs.
    """
    sorted_layers = sort_by_epoch(layers)
    pairs = []
    for i in range(len(sorted_layers) - 1):
        a = sorted_layers[i]
        b = sorted_layers[i + 1]
        if same_channel:
            chan_a = a.extra_header.get("IRENBCHAN", "")
            chan_b = b.extra_header.get("IRENBCHAN", "")
            if chan_a and chan_b and chan_a != chan_b:
                continue
        pairs.append((a, b))
    return pairs


# ── Difference image ──────────────────────────────────────────────────────────

def difference_image(
    layer_early: FITALayer,
    layer_late:  FITALayer,
    normalise:   bool = True,
) -> np.ndarray:
    """
    Compute (late - early) difference image.

    If normalise=True, both images are first normalised to the same median
    sky background before differencing, correcting for exposure/emulsion
    response differences between plates.

    Returns float32 array: positive = brighter in late epoch (new/brightened source).
                           negative = brighter in early epoch (disappeared/moved source).
    """
    a = layer_early.flux_data.copy().astype(np.float64)
    b = layer_late.flux_data.copy().astype(np.float64)

    if normalise:
        valid_a = a[np.isfinite(a)]
        valid_b = b[np.isfinite(b)]
        if valid_a.size > 0 and valid_b.size > 0:
            med_a = float(np.median(valid_a))
            med_b = float(np.median(valid_b))
            if med_a != 0 and med_b != 0:
                b = b * (med_a / med_b)

    diff = b - a
    return diff.astype(np.float32)


def significance_map(
    diff:       np.ndarray,
    box_size:   int = 31,
) -> np.ndarray:
    """
    Compute a local-background-normalised significance map (sigma units).

    Each pixel value becomes (diff - local_median) / local_std,
    where local statistics are computed in a box_size × box_size window.
    Pixels with |significance| > 3 are candidate moving/variable sources.
    """
    try:
        from scipy.ndimage import uniform_filter, generic_filter
    except ImportError:
        warnings.warn("pip install scipy for significance maps")
        finite = diff[np.isfinite(diff)]
        std = float(np.std(finite)) if finite.size > 1 else 1.0
        return (diff / max(std, 1e-30)).astype(np.float32)

    valid = np.where(np.isfinite(diff), diff, 0.0)
    local_mean = uniform_filter(valid, size=box_size)
    local_sq   = uniform_filter(valid**2, size=box_size)
    local_var  = local_sq - local_mean**2
    local_std  = np.sqrt(np.clip(local_var, 0, None))
    sig = (diff - local_mean) / np.where(local_std > 0, local_std, 1.0)
    return sig.astype(np.float32)


# ── Proper-motion detection ───────────────────────────────────────────────────

@dataclass
class ProperMotionCandidate:
    """A candidate proper-motion source detected in a blink pair."""
    x_early:     float   # pixel position in early epoch
    y_early:     float
    x_late:      float   # pixel position in late epoch
    y_late:      float
    dx_pix:      float   # displacement in x [pixels]
    dy_pix:      float   # displacement in y [pixels]
    mu_ra_maspyr:  float  # proper motion in RA  [mas/yr]
    mu_dec_maspyr: float  # proper motion in Dec [mas/yr]
    mu_total_maspyr: float
    snr_early:   float
    snr_late:    float
    delta_t_yr:  float
    ra_deg:      Optional[float] = None
    dec_deg:     Optional[float] = None


# ── Nebula / bright-source masking ───────────────────────────────────────────

def mask_extended_emission(
    data: np.ndarray,
    threshold_sigma: float = 3.0,
    grow_pix: int = 20,
) -> np.ndarray:
    """
    Build a boolean mask (True = masked) that covers bright extended emission
    — e.g., a planetary nebula halo — so it does not confuse DAOStarFinder.

    Strategy:
      1. Sigma-clip the image to find a robust sky background.
      2. Pixels above (sky_median + threshold_sigma * sky_std) are flagged.
      3. The mask is grown by grow_pix pixels (binary dilation) to catch halos.

    Returns bool array, same shape as data. True = bad / masked out.
    """
    try:
        from scipy.ndimage import binary_dilation
        _SCIPY = True
    except ImportError:
        _SCIPY = False

    finite = data[np.isfinite(data)]
    if finite.size < 100:
        return np.zeros(data.shape, dtype=bool)

    # iterative sigma-clip for sky stats
    sky = finite.copy()
    for _ in range(5):
        med = float(np.median(sky))
        std = float(np.std(sky))
        sky = sky[np.abs(sky - med) < 3.0 * std]

    sky_med = float(np.median(sky))
    sky_std = float(np.std(sky))
    threshold = sky_med + threshold_sigma * sky_std

    bright_mask = np.isfinite(data) & (data > threshold)

    if _SCIPY and grow_pix > 0:
        struct = np.ones((grow_pix * 2 + 1, grow_pix * 2 + 1), dtype=bool)
        bright_mask = binary_dilation(bright_mask, structure=struct)

    return bright_mask


# ── Gaia-guided proper-motion verification ────────────────────────────────────

def gaia_guided_pm_check(
    layer_early: FITALayer,
    layer_late:  FITALayer,
    gaia_sources: List[Dict],
    search_radius_pix: float = 8.0,
    snr_threshold: float = 3.0,
    verbose: bool = True,
) -> List[Dict]:
    """
    Verify Gaia DR3 proper-motion stars in a DSS blink pair.

    For each Gaia source, the expected pixel displacement is computed from the
    proper motion and epoch baseline, then the residual image is sampled at
    both the 'moved-from' (early) and 'moved-to' (late) predicted positions.

    Parameters
    ----------
    gaia_sources : list of dicts with keys:
        ra, dec          -- J2000 equatorial coordinates [deg]
        pmra_mas_yr      -- proper motion in RA cos(dec) [mas/yr]
        pmdec_mas_yr     -- proper motion in Dec [mas/yr]
        source_id        -- Gaia DR3 source identifier (any string)
        gmag             -- G magnitude (optional, for reporting)

    Returns a list of result dicts with:
        source_id, ra, dec, predicted_dx_pix, predicted_dy_pix,
        snr_early, snr_late, detected, note
    """
    try:
        from astropy.wcs import WCS
        from astropy.coordinates import SkyCoord
        import astropy.units as u
    except ImportError:
        warnings.warn("pip install astropy for Gaia-guided PM check")
        return []

    wcs = layer_early.wcs
    if wcs is None:
        warnings.warn("layer_early has no WCS — cannot do sky-to-pixel for Gaia check")
        return []

    epoch_a = float(layer_early.extra_header.get("EPOCH", 0))
    epoch_b = float(layer_late.extra_header.get("EPOCH",  0))
    delta_t_yr = (epoch_b - epoch_a) / 365.25

    if abs(delta_t_yr) < 0.5:
        warnings.warn(f"Epoch span only {delta_t_yr:.2f} yr — too short")
        return []

    # pixel scale in arcsec/pix from WCS
    try:
        pixel_scale_arcsec = abs(float(wcs.wcs.cdelt[1])) * 3600.0
    except Exception:
        pixel_scale_arcsec = 1.0

    diff = difference_image(layer_early, layer_late, normalise=True)
    sig  = significance_map(diff)

    results = []
    for src in gaia_sources:
        ra  = float(src["ra"])
        dec = float(src["dec"])
        pmra  = float(src.get("pmra_mas_yr", 0))    # mas/yr
        pmdec = float(src.get("pmdec_mas_yr", 0))

        # expected displacement in pixels
        # pmRA is in cos(dec) units; convert: arcsec/yr = mas/yr / 1000
        mu_ra_as_yr  = pmra  / 1000.0   # arcsec/yr
        mu_dec_as_yr = pmdec / 1000.0
        dx_expected_arcsec = mu_ra_as_yr  * delta_t_yr
        dy_expected_arcsec = mu_dec_as_yr * delta_t_yr
        dx_pix = dx_expected_arcsec / pixel_scale_arcsec
        dy_pix = dy_expected_arcsec / pixel_scale_arcsec
        mu_total_pix = np.sqrt(dx_pix**2 + dy_pix**2)

        # sky→pixel for early epoch position (J2000 / reference epoch)
        try:
            coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
            x0, y0 = wcs.world_to_pixel(coord)
            x0, y0 = float(x0), float(y0)
        except Exception as e:
            results.append({
                "source_id": src.get("source_id", "?"),
                "ra": ra, "dec": dec,
                "predicted_dx_pix": round(dx_pix, 2),
                "predicted_dy_pix": round(dy_pix, 2),
                "snr_early": None, "snr_late": None,
                "detected": False,
                "note": f"WCS projection failed: {e}",
            })
            continue

        # expected late position
        x1 = x0 + dx_pix
        y1 = y0 + dy_pix

        H, W = sig.shape
        r    = int(round(search_radius_pix))

        def _peak_snr(cx, cy):
            """Max |significance| in a box around (cx, cy)."""
            x_lo = max(0, int(cx) - r)
            x_hi = min(W, int(cx) + r + 1)
            y_lo = max(0, int(cy) - r)
            y_hi = min(H, int(cy) + r + 1)
            patch = sig[y_lo:y_hi, x_lo:x_hi]
            if patch.size == 0 or not np.any(np.isfinite(patch)):
                return 0.0
            return float(np.nanmax(np.abs(patch)))

        snr_early = _peak_snr(x0, y0)
        snr_late  = _peak_snr(x1, y1)
        detected  = (snr_early >= snr_threshold or snr_late >= snr_threshold)

        # check if in masked zone
        in_nebula_early = in_nebula_late = False
        H2, W2 = layer_early.flux_data.shape
        if 0 <= int(y0) < H2 and 0 <= int(x0) < W2:
            local = layer_early.flux_data[max(0,int(y0)-5):int(y0)+6,
                                          max(0,int(x0)-5):int(x0)+6]
            finite = local[np.isfinite(local)]
            whole  = layer_early.flux_data[np.isfinite(layer_early.flux_data)]
            if finite.size > 0 and whole.size > 0:
                sky_med = float(np.median(whole))
                sky_std = float(np.std(whole))
                in_nebula_early = float(np.median(finite)) > sky_med + 2 * sky_std

        note = (
            f"mu_total={np.sqrt(pmra**2+pmdec**2):.1f}mas/yr  "
            f"disp={mu_total_pix:.2f}px over {delta_t_yr:.1f}yr"
        )
        if in_nebula_early:
            note += "  ** IN NEBULA HALO — elevated background **"
        if not detected:
            note += "  NOT DETECTED (below threshold)"
        else:
            note += "  DETECTED"

        if verbose:
            gmag = src.get("gmag", "?")
            sid  = src.get("source_id", "?")
            print(f"  Gaia {sid}  G={gmag}  "
                  f"disp={mu_total_pix:.2f}px  "
                  f"snr_early={snr_early:.1f}  snr_late={snr_late:.1f}  "
                  f"{'DETECTED' if detected else 'not detected'}"
                  f"{'  [nebula halo]' if in_nebula_early else ''}")

        results.append({
            "source_id":         src.get("source_id", "?"),
            "ra":                ra,
            "dec":               dec,
            "gmag":              src.get("gmag"),
            "pmra_mas_yr":       pmra,
            "pmdec_mas_yr":      pmdec,
            "mu_total_mas_yr":   float(np.sqrt(pmra**2 + pmdec**2)),
            "delta_t_yr":        round(delta_t_yr, 2),
            "predicted_dx_pix":  round(dx_pix, 2),
            "predicted_dy_pix":  round(dy_pix, 2),
            "mu_total_pix":      round(mu_total_pix, 2),
            "x_early_pix":       round(x0, 1),
            "y_early_pix":       round(y0, 1),
            "x_late_pix":        round(x1, 1),
            "y_late_pix":        round(y1, 1),
            "snr_early":         round(snr_early, 2),
            "snr_late":          round(snr_late, 2),
            "in_nebula_halo":    in_nebula_early,
            "detected":          detected,
            "note":              note,
        })

    return results


def detect_proper_motion(
    layer_early:     FITALayer,
    layer_late:      FITALayer,
    sig_threshold:   float = 4.0,
    min_displacement_pix: float = 1.5,
    max_displacement_pix: float = 200.0,
    fwhm_pix:        float = 3.0,
    nebula_mask:     Optional[np.ndarray] = None,
    verbose:         bool  = True,
) -> List[ProperMotionCandidate]:
    """
    Detect proper-motion candidates between two registered, same-channel layers.

    Algorithm:
      1. Compute significance map of (late - early)
      2. Detect positive peaks (late>early) as "moved-to" positions
      3. Detect negative peaks (early>late) as "moved-from" positions
      4. Pair positive and negative peaks within max_displacement_pix
      5. Compute displacement → proper motion in mas/yr using epoch difference

    Returns a list of ProperMotionCandidate objects.
    """
    try:
        from photutils.detection import DAOStarFinder
        from astropy.stats import sigma_clipped_stats
    except ImportError:
        warnings.warn("pip install photutils for proper-motion detection")
        return []

    epoch_a = float(layer_early.extra_header.get("EPOCH", 0))
    epoch_b = float(layer_late.extra_header.get("EPOCH",  0))
    delta_t_days = epoch_b - epoch_a
    delta_t_yr   = delta_t_days / 365.25

    if abs(delta_t_yr) < 0.5:
        warnings.warn(f"Epoch difference only {delta_t_yr:.2f} yr — too short for PM detection")
        return []

    # pixel scale from WCS or header
    wcs = layer_early.wcs or layer_late.wcs
    if wcs is not None:
        pixel_scale_arcsec = abs(wcs.wcs.cdelt[1]) * 3600.0
    else:
        pixel_scale_arcsec = 1.0

    diff = difference_image(layer_early, layer_late, normalise=True)
    sig  = significance_map(diff)

    # Apply nebula mask — zero-out significance inside bright extended emission
    # so DAOStarFinder does not pick up nebula-rim artefacts as PM candidates.
    if nebula_mask is None:
        nebula_mask = mask_extended_emission(
            layer_early.flux_data, threshold_sigma=3.0, grow_pix=15
        )
    if nebula_mask is not None:
        sig = sig.copy()
        sig[nebula_mask] = 0.0

    # find positive peaks (moved-to = late epoch)
    _, med_p, std_p = sigma_clipped_stats(sig[np.isfinite(sig)], sigma=3)
    dao_pos = DAOStarFinder(fwhm=fwhm_pix, threshold=sig_threshold * max(std_p, 0.1))
    pos_src = dao_pos(sig - med_p)

    # find negative peaks (moved-from = early epoch)
    dao_neg = DAOStarFinder(fwhm=fwhm_pix, threshold=sig_threshold * max(std_p, 0.1))
    neg_src = dao_neg(-sig - med_p)   # invert to find negative peaks

    if pos_src is None or neg_src is None or len(pos_src) == 0 or len(neg_src) == 0:
        if verbose:
            print(f"  No PM candidates found (Δt={delta_t_yr:.1f} yr, "
                  f"threshold={sig_threshold:.1f}σ)")
        return []

    # photutils < 1.6 uses "xcentroid"/"ycentroid"; >= 1.6 uses "x_centroid"/"y_centroid"
    _xcol = "x_centroid" if "x_centroid" in pos_src.colnames else "xcentroid"
    _ycol = "y_centroid" if "y_centroid" in pos_src.colnames else "ycentroid"
    _xcoln = "x_centroid" if "x_centroid" in neg_src.colnames else "xcentroid"
    _ycoln = "y_centroid" if "y_centroid" in neg_src.colnames else "ycentroid"

    candidates = []
    for ps in pos_src:
        px, py = float(ps[_xcol]), float(ps[_ycol])
        best_dist = np.inf
        best_ns = None
        for ns in neg_src:
            nx, ny = float(ns[_xcoln]), float(ns[_ycoln])
            dist = np.sqrt((px - nx)**2 + (py - ny)**2)
            if dist < best_dist:
                best_dist = dist
                best_ns = (nx, ny)

        if best_ns is None:
            continue
        nx, ny = best_ns
        if best_dist < min_displacement_pix or best_dist > max_displacement_pix:
            continue

        dx = px - nx  # late - early positions
        dy = py - ny

        # convert to proper motion
        mu_ra_arcsec_yr  = (dx * pixel_scale_arcsec) / delta_t_yr
        mu_dec_arcsec_yr = (dy * pixel_scale_arcsec) / delta_t_yr
        mu_ra_mas   = mu_ra_arcsec_yr  * 1000.0
        mu_dec_mas  = mu_dec_arcsec_yr * 1000.0
        mu_total    = np.sqrt(mu_ra_mas**2 + mu_dec_mas**2)

        # sky coordinates of early position
        ra, dec = None, None
        if layer_early.wcs is not None:
            try:
                sky = layer_early.wcs.pixel_to_world(nx, ny)
                ra  = float(sky.ra.deg)
                dec = float(sky.dec.deg)
            except Exception:
                pass

        candidates.append(ProperMotionCandidate(
            x_early=nx, y_early=ny,
            x_late=px,  y_late=py,
            dx_pix=dx, dy_pix=dy,
            mu_ra_maspyr=mu_ra_mas,
            mu_dec_maspyr=mu_dec_mas,
            mu_total_maspyr=float(mu_total),
            snr_early=float(ps["peak"]),
            snr_late =float(ps["peak"]),
            delta_t_yr=delta_t_yr,
            ra_deg=ra, dec_deg=dec,
        ))

    if verbose:
        print(f"  PM detection: Δt={delta_t_yr:.1f} yr, scale={pixel_scale_arcsec:.2f}\"/px, "
              f"{len(candidates)} candidates")

    # sort by total proper motion
    candidates.sort(key=lambda c: c.mu_total_maspyr, reverse=True)
    return candidates


def candidates_to_table(candidates: List[ProperMotionCandidate]):
    """Convert a list of ProperMotionCandidate to an astropy Table."""
    if not _ASTROPY:
        raise ImportError("pip install astropy")
    if not candidates:
        return Table()
    return Table(rows=[
        {
            "RA":          c.ra_deg or 0.0,
            "DEC":         c.dec_deg or 0.0,
            "X_EARLY":     c.x_early,
            "Y_EARLY":     c.y_early,
            "X_LATE":      c.x_late,
            "Y_LATE":      c.y_late,
            "MU_RA":       c.mu_ra_maspyr,
            "MU_DEC":      c.mu_dec_maspyr,
            "MU_TOT":      c.mu_total_maspyr,
            "DELTA_T_YR":  c.delta_t_yr,
        }
        for c in candidates
    ])


# ── IrenBLink blink FITS cube ─────────────────────────────────────────────────

def build_blink_cube(
    layers:     List[FITALayer],
    same_channel: bool = True,
) -> List[FITALayer]:
    """
    Build a time-ordered FITA cube suitable for blink comparison.
    Layers are sorted by epoch; wave_cval is reused but EPOCH is primary.

    Returns the list sorted by epoch with layer_id renumbered.
    The result is saved as a normal .fita file — play it back as an animation
    with: animate_stack(cube, mode='time')
    """
    epoch_sorted = sort_by_epoch(layers)
    for i, l in enumerate(epoch_sorted, start=1):
        l.layer_id = i
    return epoch_sorted
