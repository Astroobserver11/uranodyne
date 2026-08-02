"""
SAO DS9 integration for FITA.

Two integration paths:
  1. XPA protocol: send FITA layers to a running DS9 instance via pyds9
  2. Analysis menu plugin: a shell script + this Python module that DS9 calls

DS9 analysis menu plugin format
--------------------------------
A .ds9.ana file placed alongside this script registers commands like:
    param file $filename
    ...

XPA usage example
-----------------
    from fita.plugins.ds9 import send_to_ds9
    send_to_ds9(cube)          # opens new DS9 frame per layer

Install dependency: pip install pyds9   (or use xpaset via subprocess)
"""

from __future__ import annotations
import subprocess
import tempfile
from pathlib import Path
from typing import List, Optional

import numpy as np

from fita.layer import FITALayer
from fita.cube import FITACube
from fita.flux import normalise


# ── XPA path ─────────────────────────────────────────────────────────────────

def _xpa_available() -> bool:
    try:
        import pyds9
        return True
    except ImportError:
        return False


def send_to_ds9(
    cube_or_layers,
    target: str = "DS9:*",
    lock_wcs: bool = True,
    new_frame_per_layer: bool = True,
) -> None:
    """
    Send FITA layers to SAO DS9 via XPA (requires pyds9).

    Each layer is written to a temp FITS file and loaded into DS9.
    WCS is preserved so that overlaying layers in DS9 Frame→Match→WCS works.
    """
    try:
        import pyds9
    except ImportError:
        raise ImportError("pip install pyds9")

    try:
        from astropy.io import fits
    except ImportError:
        raise ImportError("pip install astropy")

    layers: List[FITALayer] = (
        cube_or_layers.layers
        if isinstance(cube_or_layers, FITACube)
        else cube_or_layers
    )

    d = pyds9.DS9(target)

    for i, layer in enumerate(layers):
        if not layer.visible:
            continue

        with tempfile.NamedTemporaryFile(suffix=".fits", delete=False) as f:
            tmp = f.name

        hdr = fits.Header()
        hdr["FITA_LID"]  = layer.layer_id
        hdr["FITA_LNM"]  = layer.name
        hdr["FITA_FMN"]  = layer.flux_min or 0.0
        hdr["FITA_FMX"]  = layer.flux_max or 1.0
        hdr["OBJECT"]    = layer.name
        if layer.wave_cval:
            hdr["WAVECVAL"] = layer.wave_cval

        if layer.wcs is not None:
            try:
                hdr.update(layer.wcs.to_header())
            except Exception:
                pass

        hdu = fits.PrimaryHDU(data=layer.flux_data, header=hdr)
        hdu.writeto(tmp, overwrite=True)

        if new_frame_per_layer and i > 0:
            d.set("frame new")

        d.set(f"fits {tmp}")

        # auto-scale to layer's flux range
        fmin = layer.flux_min or float(np.nanmin(layer.flux_data))
        fmax = layer.flux_max or float(np.nanmax(layer.flux_data))
        d.set(f"scale limits {fmin} {fmax}")
        d.set("scale asinh")

    if lock_wcs and len(layers) > 1:
        d.set("frame lock wcs")


# ── Analysis menu .ana descriptor ────────────────────────────────────────────

DS9_ANALYSIS_TEMPLATE = """\
# FITA DS9 Analysis Plugin
# Place this file where DS9 can find it, or add via File > Analysis > Load

param FITA Layer Reselect
    flux_min entry {Flux minimum} {}
    flux_max entry {Flux maximum} {}
    stretch  entry {Stretch (linear|log|sqrt|asinh)} {asinh}
endparam

task {FITA: Reselect Flux Range} {{
    python -c "
import sys
from fita.plugins.ds9 import ds9_reselect_analysis
ds9_reselect_analysis(
    filename='$filename',
    flux_min=$flux_min,
    flux_max=$flux_max,
    stretch='$stretch',
)
"
}}

task {FITA: Show Layer Info} {{
    python -c "
from fita.plugins.ds9 import ds9_layer_info
ds9_layer_info(filename='$filename')
"
}}
"""


def write_analysis_file(out_path: str | Path) -> None:
    """Write a DS9 .ds9.ana analysis menu file."""
    Path(out_path).write_text(DS9_ANALYSIS_TEMPLATE)
    print(f"DS9 analysis file written to {out_path}")
    print("Load in DS9: File > Analysis > Load ...")


def ds9_reselect_analysis(
    filename: str,
    flux_min: float,
    flux_max: float,
    stretch: str = "asinh",
) -> None:
    """Called by DS9 analysis menu to recompute alpha for a FITA file."""
    from fita.io import read, write
    layers = read(filename)
    for l in layers:
        l.recompute_alpha(flux_min, flux_max, stretch)
    write(filename, layers, overwrite=True)
    print(f"Reselected flux range [{flux_min}, {flux_max}] with {stretch} stretch")
    print(f"Wrote updated alpha channels to {filename}")


def ds9_layer_info(filename: str) -> None:
    from fita.io import read
    layers = read(filename)
    print(f"FITA file: {filename}")
    print(f"  {len(layers)} layer(s)")
    for l in layers:
        wave = f"{l.wave_cval*1e9:.2f} nm" if l.wave_cval else "unknown"
        print(f"  [{l.layer_id}] {l.name!r}  wave={wave}  "
              f"blend={l.blend_mode}  opacity={l.opacity:.2f}  "
              f"flux=[{l.flux_min:.3g}, {l.flux_max:.3g}]")


# ── Subprocess fallback (no pyds9) ────────────────────────────────────────────

def xpaset(target: str, command: str, data: Optional[bytes] = None) -> None:
    """Send an XPA command to DS9 without pyds9 (uses xpaset binary)."""
    cmd = ["xpaset", "-p", target] + command.split()
    result = subprocess.run(cmd, input=data, capture_output=True)
    if result.returncode != 0:
        raise RuntimeError(f"xpaset failed: {result.stderr.decode()}")
