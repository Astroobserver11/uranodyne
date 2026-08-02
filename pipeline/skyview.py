"""
URANODYNE / IrenBLink — SkyView data acquisition.

Fetches survey cutouts from NASA SkyView via astroquery and wraps them as
FITALayer objects, pre-tagged with the correct epoch, wavelength, and
instrument calibration metadata.

Requires: pip install astroquery

Offline / test mode
-------------------
Set FITA_SKYVIEW_CACHE=<dir> environment variable to cache downloaded FITS
files on disk.  Subsequent calls for the same (ra, dec, radius, survey)
return the cached file without hitting the network.
"""

from __future__ import annotations
import os
import hashlib
import warnings
from pathlib import Path
from typing import List, Optional, Union

import numpy as np

from fita.layer import FITALayer
from uranodyne.calibration import FluxCalibrator
from .surveys import Survey, ALL_SURVEYS, IRENB_PRESETS


_CACHE_DIR_ENV = "FITA_SKYVIEW_CACHE"


def _cache_dir() -> Optional[Path]:
    d = os.environ.get(_CACHE_DIR_ENV)
    if d:
        p = Path(d)
        p.mkdir(parents=True, exist_ok=True)
        return p
    return None


def _cache_key(ra: float, dec: float, radius_arcmin: float, survey_name: str,
               pixels: int) -> str:
    s = f"{ra:.6f}_{dec:.6f}_{radius_arcmin:.3f}_{survey_name}_{pixels}"
    return hashlib.md5(s.encode()).hexdigest()[:12]


def fetch_survey(
    ra_deg:        float,
    dec_deg:       float,
    radius_arcmin: float,
    survey:        Union[str, Survey],
    pixels:        int = 500,
    layer_id:      int = 1,
    calibrate:     bool = True,
    verbose:       bool = True,
) -> Optional[FITALayer]:
    """
    Fetch a single survey cutout from NASA SkyView and return a FITALayer.

    Parameters
    ----------
    ra_deg, dec_deg   : field centre (degrees, J2000)
    radius_arcmin     : half-width of cutout in arcmin
    survey            : Survey object or ALL_SURVEYS key string
    pixels            : output image size in pixels (square)
    layer_id          : FITALayer index to assign
    calibrate         : if True, apply FluxCalibrator to convert to Jy
    """
    try:
        from astroquery.skyview import SkyView
        from astropy.coordinates import SkyCoord
        import astropy.units as u
    except ImportError:
        raise ImportError("pip install astroquery astropy")

    if isinstance(survey, str):
        survey = ALL_SURVEYS.get(survey.upper())
        if survey is None:
            raise ValueError(f"Unknown survey key. Available: {list(ALL_SURVEYS.keys())}")

    # cache check
    cdir = _cache_dir()
    cache_key = _cache_key(ra_deg, dec_deg, radius_arcmin, survey.skyview_name, pixels)
    cache_path = cdir / f"{cache_key}.fits" if cdir else None

    if cache_path and cache_path.exists():
        from astropy.io import fits as _fits
        from astropy.wcs import WCS
        if verbose:
            print(f"  [cache] {survey.key}")
        with _fits.open(str(cache_path)) as hdul:
            data = hdul[0].data.astype(np.float32)
            hdr  = hdul[0].header
            wcs  = WCS(hdr)
    else:
        coord = SkyCoord(ra=ra_deg, dec=dec_deg, unit="deg", frame="icrs")
        size  = u.Quantity(radius_arcmin * 2, unit="arcmin")

        if verbose:
            print(f"  [fetch] {survey.skyview_name} at ({ra_deg:.3f}, {dec_deg:+.3f}) r={radius_arcmin:.1f}'")

        try:
            imgs = SkyView.get_images(
                position=coord,
                survey=[survey.skyview_name],
                width=size, height=size,
                pixels=pixels,
            )
        except Exception as e:
            warnings.warn(f"SkyView fetch failed for {survey.skyview_name}: {e}")
            return None

        if not imgs:
            warnings.warn(f"No data returned for {survey.skyview_name}")
            return None

        from astropy.wcs import WCS
        hdu  = imgs[0][0]
        data = hdu.data.astype(np.float32)
        hdr  = hdu.header
        wcs  = WCS(hdr)

        if cache_path:
            hdu.writeto(str(cache_path), overwrite=True)

    # apply calibration
    cal = FluxCalibrator()
    flux_jy, note, meta = cal.calibrate(
        data, instrument_key=survey.instrument_key,
        wave_m=survey.wave_cval_m, verbose=False,
    )

    layer = FITALayer.from_array(
        flux_jy if calibrate else data,
        layer_id   = layer_id,
        name       = survey.key,
        wave_cval  = survey.wave_cval_m,
        wave_bwid  = survey.wave_bwid_m,
        stretch_mode = "asinh",
        wcs        = wcs,
    )
    layer.extra_header["SURVEY"]   = survey.skyview_name
    layer.extra_header["EPOCH"]    = survey.epoch_mjd
    layer.extra_header["BUNIT"]    = "Jy" if calibrate else survey.bunit
    layer.extra_header["CALTYPE"]  = meta.get("CALTYPE", "NONE")
    layer.extra_header["INSTKEY"]  = survey.instrument_key
    layer.extra_header["IRENBCHAN"]= survey.irenb_channel
    layer.extra_header["COLORHEX"] = survey.color_hex

    if verbose:
        print(f"    -> shape={layer.shape}  wave={survey.wave_cval_m*1e6:.2f}um  "
              f"epoch_mjd={survey.epoch_mjd:.0f}  cal={meta.get('CALTYPE','?')}")
    return layer


def fetch_preset(
    ra_deg:        float,
    dec_deg:       float,
    radius_arcmin: float,
    preset:        str = "IRENB_FULL",
    pixels:        int = 500,
    calibrate:     bool = True,
    verbose:       bool = True,
) -> List[FITALayer]:
    """
    Fetch all surveys in a named IrenBLink preset and return a list of FITALayers
    sorted by wavelength.

    preset: one of the keys in surveys.IRENB_PRESETS
      'IRENB_FULL'   — all 12 IrenBLink surveys
      'RAB_PLUS'     — DSS optical blink (DSS2 R + B)
      'WISE_SHORT'   — WISE W1 + W2
      'WISE_LONG'    — WISE W3 + W4
      'TWOMASS_JHK'  — 2MASS J, H, K
      'DSS_BLINK_R'  — DSS1 + DSS2 Red (proper-motion baseline)
    """
    surveys_list = IRENB_PRESETS.get(preset.upper())
    if surveys_list is None:
        raise ValueError(f"Unknown preset {preset!r}. Available: {list(IRENB_PRESETS.keys())}")

    if verbose:
        print(f"\nFetching IrenBLink preset '{preset}' — {len(surveys_list)} surveys")
        print(f"  Field: RA={ra_deg:.4f} Dec={dec_deg:+.4f}  r={radius_arcmin:.1f}'")

    layers = []
    for i, survey in enumerate(surveys_list):
        layer = fetch_survey(
            ra_deg, dec_deg, radius_arcmin, survey,
            pixels=pixels, layer_id=i + 1,
            calibrate=calibrate, verbose=verbose,
        )
        if layer is not None:
            layers.append(layer)

    # sort by wavelength
    layers.sort(key=lambda l: l.wave_cval or 0)
    for i, l in enumerate(layers, start=1):
        l.layer_id = i

    if verbose:
        print(f"  Fetched {len(layers)}/{len(surveys_list)} layers successfully")
    return layers
