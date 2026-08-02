"""
qFITSView integration hints for FITA.

qFITSView (ESO) natively reads FITS multi-extension files and can display
image cubes.  FITA files are valid FITS multi-extension files, so qFITSView
will open them directly.

This module documents:
  - How qFITSView sees FITA HDUs
  - Export helpers that produce qFITSView-friendly layouts
  - Colour composite export for RGB display

qFITSView notes
---------------
- It renders each IMAGE extension independently.  The FITA layout
  (alternating FLUX_*/ALPHA_* extensions) works without modification.
- To show the alpha-composited result, call export_rgb_fits() below and
  open the RGB cube in qFITSView, which will show it as a 3-plane RGB cube.
- qFITSView supports CFITSIO tile-compressed FITS (Rice, Hcompress, GZIP).

ESA FITS Liberator integration
-------------------------------
FITS Liberator (https://www.eso.org/public/tools/fitsLiberator/) is an
open-source plugin for Photoshop/GIMP that reads FITS and applies stretch
functions.  Since FITA files are valid FITS, Liberator can open the FLUX_*
extensions directly.  The FITA alpha channels can then be imported as
selection masks in Photoshop.

Call write_liberator_sidecar() to produce a JSON file that tells a custom
Liberator macro which extension pairs belong to FITA layers.
"""

from __future__ import annotations
import json
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np

try:
    from astropy.io import fits
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

from fita.layer import FITALayer
from fita.cube import FITACube
from fita.flux import normalise, stretch as flux_stretch


def export_rgb_fits(
    cube: FITACube,
    out_path: str | Path,
    r_layer_id: int,
    g_layer_id: int,
    b_layer_id: int,
    stretch_mode: str = "asinh",
    overwrite: bool = True,
) -> None:
    """
    Produce a 3-plane RGB FITS cube from three FITA layers.

    The result is a standard FITS IMAGE with NAXIS3=3, readable by
    qFITSView as an RGB image.  Flux-to-display conversion uses the
    layer's stored flux_min/flux_max and the requested stretch.
    """
    if not _ASTROPY:
        raise ImportError("pip install astropy")

    def _get_display(layer_id: int) -> np.ndarray:
        layer = cube.get_layer(layer_id)
        if layer is None:
            raise ValueError(f"Layer {layer_id} not found")
        fmin = layer.flux_min or float(np.nanmin(layer.flux_data))
        fmax = layer.flux_max or float(np.nanmax(layer.flux_data))
        normed = normalise(layer.flux_data, fmin, fmax)
        return flux_stretch(normed, mode=stretch_mode)

    r = _get_display(r_layer_id)
    g = _get_display(g_layer_id)
    b = _get_display(b_layer_id)

    # pad/crop to common shape
    H = max(r.shape[0], g.shape[0], b.shape[0])
    W = max(r.shape[1], g.shape[1], b.shape[1])

    def pad(arr):
        out = np.zeros((H, W), dtype=np.float32)
        out[:arr.shape[0], :arr.shape[1]] = arr
        return out

    cube_data = np.stack([pad(r), pad(g), pad(b)], axis=0)  # (3, H, W)

    hdr = fits.Header()
    hdr["NAXIS"]  = 3
    hdr["CTYPE3"] = "RGB"
    hdr.add_comment("RGB cube exported from FITA via qFITSView helper")
    hdr.add_comment(f"R=layer {r_layer_id}, G=layer {g_layer_id}, B=layer {b_layer_id}")

    fits.PrimaryHDU(data=cube_data, header=hdr).writeto(
        str(out_path), overwrite=overwrite
    )


def write_liberator_sidecar(
    fita_path: str | Path,
    layers: List[FITALayer],
    out_path: Optional[str | Path] = None,
) -> None:
    """
    Write a JSON sidecar file for ESA FITS Liberator macro integration.

    The JSON lists each layer's FLUX and ALPHA extension names, flux range,
    and blend mode, allowing a Liberator macro to load them as layer pairs.
    """
    fita_path = Path(fita_path)
    if out_path is None:
        out_path = fita_path.with_suffix(".fita_liberator.json")

    doc = {
        "fita_file": fita_path.name,
        "liberator_format": "1.0",
        "layers": [],
    }

    for layer in layers:
        from fita.spec import flux_extname, alpha_extname
        doc["layers"].append({
            "id":           layer.layer_id,
            "name":         layer.name,
            "flux_ext":     flux_extname(layer.layer_id),
            "alpha_ext":    alpha_extname(layer.layer_id),
            "flux_min":     layer.flux_min,
            "flux_max":     layer.flux_max,
            "blend_mode":   layer.blend_mode,
            "opacity":      layer.opacity,
            "xoffset":      layer.xoffset,
            "yoffset":      layer.yoffset,
            "wave_cval_nm": (layer.wave_cval * 1e9) if layer.wave_cval else None,
        })

    Path(out_path).write_text(json.dumps(doc, indent=2))
    print(f"FITS Liberator sidecar written: {out_path}")


def tile_compress_fita(
    in_path: str | Path,
    out_path: str | Path,
    algorithm: str = "RICE_1",
) -> None:
    """
    Rewrite a FITA file with CFITSIO tile compression on all IMAGE extensions.
    Reduces file size while keeping FITS compatibility for qFITSView.
    algorithm: 'RICE_1' | 'GZIP_1' | 'GZIP_2' | 'HCOMPRESS_1'
    """
    if not _ASTROPY:
        raise ImportError("pip install astropy")

    with fits.open(str(in_path)) as hdul:
        new_hdul = fits.HDUList()
        for hdu in hdul:
            if isinstance(hdu, fits.ImageHDU) and hdu.data is not None:
                comp_hdu = fits.CompImageHDU(
                    data=hdu.data,
                    header=hdu.header,
                    compression_type=algorithm,
                )
                comp_hdu.name = hdu.name
                new_hdul.append(comp_hdu)
            else:
                new_hdul.append(hdu)
        new_hdul.writeto(str(out_path), overwrite=True)
    print(f"Tile-compressed FITA written: {out_path} (algorithm={algorithm})")
