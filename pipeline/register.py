"""
URANODYNE / IrenBLink — sub-pixel astrometric registration.

After WCS reprojection all layers share the same pixel grid in theory.
In practice, digitisation errors in DSS plate scans and SkyView cutout
interpolation introduce residual offsets of 0.5–2 arcsec between plates.
This module corrects them to sub-pixel accuracy using:

  1. Source detection with DAOStarFinder (photutils)
  2. Cross-match to 2MASS Point Source Catalog (astroquery.vizier)
  3. Compute median RA/Dec residual → pixel shift
  4. Apply integer + sub-pixel shift via scipy.ndimage.shift

The 2MASS PSC has absolute astrometry better than 0.1 arcsec (rms),
making it the ideal reference for DSS (~1.7"/pix) alignment.

Requires: pip install photutils astroquery scipy
"""

from __future__ import annotations
import warnings
from typing import List, Optional, Tuple, Dict

import numpy as np

try:
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

from fita.layer import FITALayer


def detect_sources(
    data:        np.ndarray,
    fwhm_pix:    float = 3.0,
    threshold_sigma: float = 5.0,
    max_sources: int  = 200,
) -> Optional[np.ndarray]:
    """
    Detect point sources using DAOStarFinder.

    Returns an astropy Table with columns [xcentroid, ycentroid, peak, flux]
    or None if photutils is not available.
    """
    try:
        from photutils.detection import DAOStarFinder
        from astropy.stats import sigma_clipped_stats
    except ImportError:
        warnings.warn("pip install photutils for sub-pixel registration")
        return None

    finite = data[np.isfinite(data)]
    if finite.size < 100:
        return None

    _, median, std = sigma_clipped_stats(finite, sigma=3.0)
    if std <= 0:
        return None

    finder = DAOStarFinder(fwhm=fwhm_pix, threshold=threshold_sigma * std)
    sources = finder(data - median)
    if sources is None or len(sources) == 0:
        return None

    sources.sort("peak")
    sources.reverse()
    return sources[:max_sources]


def query_2mass_catalog(
    ra_deg:        float,
    dec_deg:       float,
    radius_arcmin: float,
    max_stars:     int = 300,
) -> Optional[object]:
    """
    Query 2MASS PSC via VizieR and return an astropy Table with
    [ra, dec, j_m, h_m, k_m] columns.
    """
    try:
        from astroquery.vizier import Vizier
        v = Vizier(columns=["RAJ2000", "DEJ2000", "Jmag", "Hmag", "Kmag"],
                   row_limit=max_stars)
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg)
        result = v.query_region(coord, radius=radius_arcmin * u.arcmin,
                                catalog="II/246")
        if result and len(result) > 0:
            return result[0]
        return None
    except Exception as e:
        warnings.warn(f"2MASS catalog query failed: {e}")
        return None


def compute_shift(
    layer:         FITALayer,
    ref_ra_deg:    float,
    ref_dec_deg:   float,
    radius_arcmin: float,
    fwhm_pix:      float = 3.0,
    verbose:       bool  = True,
) -> Tuple[float, float]:
    """
    Compute the (dx, dy) pixel shift needed to align this layer to 2MASS PSC.

    Returns (dx, dy) in pixels — positive dx means shift right.
    Returns (0, 0) if no correction can be computed.
    """
    if not _ASTROPY or layer.wcs is None:
        return 0.0, 0.0

    sources = detect_sources(layer.flux_data, fwhm_pix=fwhm_pix)
    if sources is None or len(sources) < 5:
        if verbose:
            print(f"    {layer.name}: too few sources for registration ({0 if sources is None else len(sources)})")
        return 0.0, 0.0

    cat = query_2mass_catalog(ref_ra_deg, ref_dec_deg, radius_arcmin)
    if cat is None or len(cat) < 5:
        if verbose:
            print(f"    {layer.name}: 2MASS catalog query returned no stars")
        return 0.0, 0.0

    try:
        # photutils < 1.6 uses "xcentroid"/"ycentroid"; >= 1.6 uses "x_centroid"/"y_centroid"
        _xcol = "x_centroid" if "x_centroid" in sources.colnames else "xcentroid"
        _ycol = "y_centroid" if "y_centroid" in sources.colnames else "ycentroid"

        # Convert detected pixel positions to sky coords
        xs = np.array(sources[_xcol])
        ys = np.array(sources[_ycol])
        sky_detected = layer.wcs.pixel_to_world(xs, ys)

        # 2MASS positions
        ra_cat  = np.array(cat["RAJ2000"])
        dec_cat = np.array(cat["DEJ2000"])
        sky_cat = SkyCoord(ra=ra_cat * u.deg, dec=dec_cat * u.deg)

        # cross-match — try 5" first, relax to 10" then 15" for plate-scanned DSS
        idx, sep, _ = sky_detected.match_to_catalog_sky(sky_cat)
        for match_radius in (5.0, 10.0, 15.0):
            good = sep.arcsec < match_radius
            if good.sum() >= 3:
                break

        if good.sum() < 3:
            if verbose:
                print(f"    {layer.name}: only {good.sum()} cross-matches "
                      f"< {match_radius}\" — skip")
            return 0.0, 0.0

        # median residual in sky coords → pixel shift
        dra  = (sky_detected[good].ra.deg  - sky_cat[idx[good]].ra.deg)  * np.cos(np.radians(ref_dec_deg))
        ddec = (sky_detected[good].dec.deg - sky_cat[idx[good]].dec.deg)

        cdelt_x = abs(layer.wcs.wcs.cdelt[0])  # deg/pixel
        cdelt_y = abs(layer.wcs.wcs.cdelt[1])

        dx = -float(np.median(dra))  / cdelt_x
        dy = -float(np.median(ddec)) / cdelt_y

        if verbose:
            print(f"    {layer.name}: {good.sum()} matches (<{match_radius}\"), "
                  f"shift=({dx:+.2f}, {dy:+.2f}) pix  "
                  f"[median sep={float(np.median(sep.arcsec[good])):.2f}\"]")
        return dx, dy

    except Exception as e:
        warnings.warn(f"Registration failed for {layer.name}: {e}")
        return 0.0, 0.0


def apply_shift(
    layer: FITALayer,
    dx:    float,
    dy:    float,
) -> FITALayer:
    """
    Apply a sub-pixel shift (dx, dy) to a FITALayer using cubic spline interpolation.

    The WCS CRPIX is updated to preserve sky-coordinate accuracy.
    """
    try:
        from scipy.ndimage import shift as nd_shift
    except ImportError:
        warnings.warn("pip install scipy for sub-pixel shifts")
        layer.extra_header["DX_REG"] = 0.0
        layer.extra_header["DY_REG"] = 0.0
        return layer

    if abs(dx) < 0.01 and abs(dy) < 0.01:
        layer.extra_header["DX_REG"] = 0.0
        layer.extra_header["DY_REG"] = 0.0
        return layer

    shifted = nd_shift(
        layer.flux_data,
        shift=[dy, dx],   # ndimage: (row, col) = (y, x)
        order=3,
        mode="constant",
        cval=np.nan,
    ).astype(np.float32)

    new_layer = FITALayer.from_array(
        shifted,
        layer_id   = layer.layer_id,
        name       = layer.name,
        wave_cval  = layer.wave_cval,
        wave_bwid  = layer.wave_bwid,
        blend_mode = layer.blend_mode,
        opacity    = layer.opacity,
        xoffset    = layer.xoffset,
        yoffset    = layer.yoffset,
        stretch_mode = "asinh",
    )

    # update WCS CRPIX to reflect the shift
    if layer.wcs is not None:
        import copy
        new_wcs = copy.deepcopy(layer.wcs)
        new_wcs.wcs.crpix[0] += dx
        new_wcs.wcs.crpix[1] += dy
        new_wcs.wcs.set()
        new_layer.wcs = new_wcs
    else:
        new_layer.wcs = layer.wcs

    new_layer.extra_header = dict(layer.extra_header)
    new_layer.extra_header["DX_REG"] = round(dx, 4)
    new_layer.extra_header["DY_REG"] = round(dy, 4)
    return new_layer


def register_stack(
    layers:        List[FITALayer],
    ref_ra_deg:    float,
    ref_dec_deg:   float,
    radius_arcmin: float,
    skip_keys:     Optional[List[str]] = None,
    verbose:       bool = True,
) -> List[FITALayer]:
    """
    Register all layers to 2MASS PSC astrometry.

    Layers whose names contain any string in skip_keys are passed through
    without shift (useful for already-accurate layers like 2MASS itself).

    Returns a new list of registered FITALayer objects.
    """
    skip_keys = skip_keys or ["2MASS"]

    if verbose:
        print(f"\nSub-pixel registration to 2MASS PSC ({len(layers)} layers):")

    registered = []
    for layer in layers:
        skip = any(k.upper() in layer.name.upper() for k in skip_keys)
        if skip:
            if verbose:
                print(f"    {layer.name}: reference layer — no shift applied")
            layer.extra_header["DX_REG"] = 0.0
            layer.extra_header["DY_REG"] = 0.0
            registered.append(layer)
            continue

        fwhm_pix = max(
            layer.extra_header.get("PSF_PIX", 3.0),
            2.0,
        )
        dx, dy = compute_shift(
            layer, ref_ra_deg, ref_dec_deg, radius_arcmin,
            fwhm_pix=fwhm_pix, verbose=verbose,
        )
        registered.append(apply_shift(layer, dx, dy))

    return registered
