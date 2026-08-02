"""
URANODYNE / IrenBLink — WCS reprojection to a common astrometric frame.

All surveys fetched by skyview.py have different pixel scales, orientations,
and coordinate grids.  This module reprojects them all to a single target WCS
so they are pixel-aligned for compositing, blink comparison, and proper-motion
measurement.

The reference frame is always 2MASS-derived (best all-sky astrometric solution
available without GAIA for the full sky).  Where 2MASS is not fetched, we build
a synthetic TAN WCS from the field centre.

Requires: pip install reproject astropy
"""

from __future__ import annotations
import warnings
from typing import List, Optional, Tuple, Union

import numpy as np

try:
    from astropy.io import fits
    from astropy.wcs import WCS
    import astropy.units as u
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

try:
    from reproject import reproject_interp
    from reproject.mosaicking import find_optimal_celestial_wcs
    _REPROJECT = True
except ImportError:
    _REPROJECT = False

from fita.layer import FITALayer


def _require_reproject():
    if not _REPROJECT:
        raise ImportError("pip install reproject")
    if not _ASTROPY:
        raise ImportError("pip install astropy")


def make_target_wcs(
    ra_deg:         float,
    dec_deg:        float,
    radius_arcmin:  float,
    pixel_scale_arcsec: float = 1.0,
    projection:     str = "TAN",
) -> Tuple[WCS, Tuple[int, int]]:
    """
    Build a simple TAN (gnomonic) target WCS centred on (ra, dec).

    Returns (wcs, (ny, nx)) where the image is square with pixel_scale_arcsec
    spacing.

    This is the canonical output frame for all IrenBLink composites — set
    pixel_scale_arcsec = 1.0 for the standard 1 arcsec/pixel grid.
    """
    _require_reproject()
    n_pix = int(round(radius_arcmin * 2 * 60.0 / pixel_scale_arcsec))
    n_pix = max(n_pix, 64)
    cx = (n_pix + 1) / 2.0
    cy = (n_pix + 1) / 2.0

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [cx, cy]
    wcs.wcs.crval = [ra_deg, dec_deg]
    wcs.wcs.cdelt = [-pixel_scale_arcsec / 3600.0,
                      pixel_scale_arcsec / 3600.0]
    wcs.wcs.ctype = [f"RA---{projection}", f"DEC--{projection}"]
    wcs.wcs.set()
    return wcs, (n_pix, n_pix)


def reproject_layer(
    layer:      FITALayer,
    target_wcs: WCS,
    target_shape: Tuple[int, int],
    order:      str = "bilinear",
) -> FITALayer:
    """
    Reproject a single FITALayer to target_wcs / target_shape.

    order: 'nearest-neighbor' | 'bilinear' | 'biquadratic' | 'bicubic'
           Use 'bilinear' for science images; 'nearest-neighbor' for masks.

    Returns a new FITALayer with reprojected flux and recomputed alpha.
    The original layer's WCS is replaced by target_wcs.
    """
    _require_reproject()

    if layer.wcs is None:
        warnings.warn(f"Layer {layer.layer_id} ({layer.name}) has no WCS — skipping reproject")
        return layer

    # Build a minimal FITS header for the input
    in_hdr = layer.wcs.to_header()
    in_hdr["NAXIS"]  = 2
    in_hdr["NAXIS1"] = layer.shape[1]
    in_hdr["NAXIS2"] = layer.shape[0]

    order_map = {
        "nearest-neighbor": 0,
        "bilinear": 1,
        "biquadratic": 2,
        "bicubic": 3,
    }
    interp_order = order_map.get(order, 1)

    reprojected, footprint = reproject_interp(
        (layer.flux_data, in_hdr),
        target_wcs,
        shape_out=target_shape,
        order=interp_order,
        return_footprint=True,
    )

    reprojected = reprojected.astype(np.float32)
    # pixels outside the input coverage → NaN
    reprojected[footprint == 0] = np.nan

    new_layer = FITALayer.from_array(
        reprojected,
        layer_id   = layer.layer_id,
        name       = layer.name,
        wave_cval  = layer.wave_cval,
        wave_bwid  = layer.wave_bwid,
        blend_mode = layer.blend_mode,
        opacity    = layer.opacity,
        xoffset    = 0.0,
        yoffset    = 0.0,
        wcs        = target_wcs,
        stretch_mode = "asinh",
    )
    new_layer.extra_header = dict(layer.extra_header)
    new_layer.extra_header["REPROJCT"] = order
    return new_layer


def reproject_stack(
    layers:         List[FITALayer],
    target_wcs:     Optional[WCS] = None,
    target_shape:   Optional[Tuple[int, int]] = None,
    pixel_scale_arcsec: float = 1.0,
    ra_deg:         Optional[float] = None,
    dec_deg:        Optional[float] = None,
    radius_arcmin:  Optional[float] = None,
    order:          str = "bilinear",
    verbose:        bool = True,
) -> List[FITALayer]:
    """
    Reproject a list of FITALayers to a common WCS frame.

    If target_wcs is None, a 1 arcsec/pixel TAN grid centred on
    (ra_deg, dec_deg) is created automatically.

    If target_wcs is None AND ra_deg is None, the optimal WCS is inferred
    from the input layers using reproject.mosaicking.find_optimal_celestial_wcs.

    Returns a new list of FITALayers all on the same pixel grid, xoffset=yoffset=0.
    """
    _require_reproject()

    if target_wcs is None:
        if ra_deg is not None and dec_deg is not None and radius_arcmin is not None:
            target_wcs, target_shape = make_target_wcs(
                ra_deg, dec_deg, radius_arcmin, pixel_scale_arcsec
            )
            if verbose:
                print(f"  Target WCS: TAN {target_shape[1]}x{target_shape[0]}px "
                      f"@ {pixel_scale_arcsec:.1f}\"/px")
        else:
            # infer from layers that have WCS
            wcs_list = []
            shape_list = []
            for l in layers:
                if l.wcs is not None:
                    hdr = l.wcs.to_header()
                    hdr["NAXIS"] = 2
                    hdr["NAXIS1"] = l.shape[1]
                    hdr["NAXIS2"] = l.shape[0]
                    wcs_list.append((l.flux_data, hdr))
                    shape_list.append(l.shape)
            if not wcs_list:
                warnings.warn("No WCS found in any layer — returning layers unchanged")
                return layers
            target_wcs, target_shape = find_optimal_celestial_wcs(wcs_list)
            if verbose:
                print(f"  Auto target WCS: {target_shape}")

    out_layers = []
    for layer in layers:
        if verbose:
            print(f"  Reprojecting layer {layer.layer_id}: {layer.name} "
                  f"({layer.shape[1]}x{layer.shape[0]}) -> {target_shape[1]}x{target_shape[0]}")
        out_layers.append(
            reproject_layer(layer, target_wcs, target_shape, order=order)
        )

    return out_layers


def align_to_reference(
    layers:    List[FITALayer],
    ref_key:   str = "2MASS_J",
    order:     str = "bilinear",
    verbose:   bool = True,
) -> List[FITALayer]:
    """
    Reproject all layers to the WCS of the layer whose name matches ref_key.
    2MASS-J is the default astrometric anchor (sub-arcsec absolute accuracy).
    """
    ref = next((l for l in layers if ref_key in l.name.upper()), None)
    if ref is None:
        warnings.warn(f"Reference layer '{ref_key}' not found — using first layer")
        ref = layers[0]
    if ref.wcs is None:
        warnings.warn(f"Reference layer has no WCS — aborting alignment")
        return layers

    target_wcs   = ref.wcs
    target_shape = ref.shape

    if verbose:
        print(f"  Aligning to reference: {ref.name}  shape={target_shape}")

    return reproject_stack(
        layers,
        target_wcs=target_wcs,
        target_shape=target_shape,
        order=order,
        verbose=verbose,
    )
