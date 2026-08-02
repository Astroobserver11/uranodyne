"""
SAO DS9 integration via SAMP (Simple Application Messaging Protocol).

This is the Windows-native alternative to pyds9/XPA.
Requires: pip install astropy   (astropy.samp is built-in since astropy 0.4)
          DS9 must be running and have its SAMP hub registered.

How SAMP works
--------------
1. DS9 starts a local SAMP hub automatically when launched, or you can start
   one manually from DS9 > File > SAMP > Start Hub.
2. This module registers as a SAMP client and sends FITS image load
   messages to DS9.
3. The file is written to a temporary directory and loaded by URL
   (file:// or http://; DS9 accepts file:// on the same machine).

Usage
-----
    from uranodyne.plugins.samp_ds9 import send_to_ds9_samp

    # send all layers in a FITACube
    from fita.io import read
    layers = read("m27_full.fita")
    send_to_ds9_samp(layers)

    # send only the DSS2 Red layer
    send_to_ds9_samp([layers[0]], layer_filter=lambda l: "DSS2" in l.name)

    # load a complete FITA file into DS9 (shows one extension at a time)
    send_fita_to_ds9_samp("m27_full.fita")
"""

from __future__ import annotations
import os
import tempfile
import warnings
from pathlib import Path
from typing import List, Optional, Callable

import numpy as np


# ── SAMP helpers ─────────────────────────────────────────────────────────────

def _require_samp():
    """Raise a helpful error if astropy.samp is not available."""
    try:
        from astropy.samp import SAMPIntegratedClient
        return SAMPIntegratedClient
    except ImportError:
        raise ImportError(
            "astropy.samp not available. "
            "Install astropy: pip install astropy"
        )


def _connect() -> "SAMPIntegratedClient":
    """
    Connect to the running SAMP hub (started by DS9 or another hub).

    Raises RuntimeError if no hub is running.
    """
    SAMPIntegratedClient = _require_samp()
    client = SAMPIntegratedClient(name="URANODYNE/FITA", description="FITA multi-band viewer")
    try:
        client.connect()
    except Exception as e:
        raise RuntimeError(
            f"Cannot connect to SAMP hub: {e}\n"
            "Make sure DS9 is running and the SAMP hub is started:\n"
            "  In DS9: File > SAMP > Start Hub  (or it starts automatically)."
        ) from e
    return client


def _path_to_url(path: str) -> str:
    """Convert a local path to a file:// URL."""
    abs_path = os.path.abspath(path)
    # Windows paths need forward slashes and a leading /
    url = Path(abs_path).as_uri()
    return url


# ── Core send function ────────────────────────────────────────────────────────

def send_to_ds9_samp(
    layers_or_cube,
    layer_filter: Optional[Callable] = None,
    new_frame_per_layer: bool = True,
    stretch: str = "asinh",
    tmp_dir: Optional[str] = None,
    verbose: bool = True,
) -> None:
    """
    Send FITA layers to SAO DS9 via SAMP.

    Each layer is written to a temporary FITS file and loaded into DS9
    via the SAMP image.load.fits MType.  WCS is preserved in each FITS file
    so DS9 Frame > Match > WCS works across all layers.

    Parameters
    ----------
    layers_or_cube  : FITACube or list of FITALayer
    layer_filter    : optional callable(layer) -> bool to select layers
    new_frame_per_layer : open a new DS9 frame for each layer (default True)
    stretch         : 'asinh' | 'log' | 'sqrt' | 'linear' — DS9 scale function
    tmp_dir         : directory for temp FITS files (default: system temp)
    verbose         : print progress
    """
    from fita.layer import FITALayer
    from fita.cube  import FITACube

    if isinstance(layers_or_cube, FITACube):
        layers: List[FITALayer] = layers_or_cube.layers
    else:
        layers = list(layers_or_cube)

    if layer_filter is not None:
        layers = [l for l in layers if layer_filter(l)]

    if not layers:
        warnings.warn("No layers to send (empty list or all filtered out)")
        return

    try:
        from astropy.io import fits
    except ImportError:
        raise ImportError("pip install astropy")

    client = _connect()
    tmp_root = Path(tmp_dir) if tmp_dir else Path(tempfile.gettempdir()) / "fita_samp"
    tmp_root.mkdir(parents=True, exist_ok=True)

    try:
        if verbose:
            print(f"SAMP: connected to hub  →  sending {len(layers)} layer(s) to DS9")

        for i, layer in enumerate(layers):
            if not layer.visible:
                continue

            # Build a minimal FITS header
            hdr = fits.Header()
            hdr["OBJECT"]   = layer.name[:68]
            hdr["FITA_LID"] = layer.layer_id
            hdr["FITA_LNM"] = layer.name[:68]
            hdr["FITA_BLD"] = layer.blend_mode

            if layer.wave_cval is not None:
                w = layer.wave_cval
                hdr["WAVECVAL"] = w
                if w < 1e-6:
                    hdr["WAVEDESC"] = f"{w*1e9:.1f} nm"
                else:
                    hdr["WAVEDESC"] = f"{w*1e6:.2f} um"

            if layer.wcs is not None:
                try:
                    hdr.update(layer.wcs.to_header())
                except Exception:
                    pass

            # Write flux data to temp FITS
            safe_name = "".join(c if c.isalnum() or c in "-_." else "_"
                                for c in layer.name)
            tmp_path = tmp_root / f"fita_layer_{layer.layer_id:03d}_{safe_name}.fits"
            fits.PrimaryHDU(data=layer.flux_data, header=hdr).writeto(
                str(tmp_path), overwrite=True
            )

            url = _path_to_url(str(tmp_path))

            # Send via SAMP image.load.fits
            params = {
                "url":     url,
                "image-id": str(layer.layer_id),
                "name":    layer.name,
            }
            if new_frame_per_layer and i > 0:
                # Ask DS9 to create a new frame first
                try:
                    client.notify_all({
                        "samp.mtype":  "ds9.set",
                        "samp.params": {"cmd": "frame new"},
                    })
                except Exception:
                    pass  # DS9 may not support ds9.set — harmless

            client.notify_all({
                "samp.mtype":  "image.load.fits",
                "samp.params": params,
            })

            # Set scale
            try:
                client.notify_all({
                    "samp.mtype":  "ds9.set",
                    "samp.params": {"cmd": f"scale {stretch}"},
                })
            except Exception:
                pass

            if verbose:
                w_str = ""
                if layer.wave_cval:
                    w = layer.wave_cval
                    w_str = f"  λ={'%.0fnm'%(w*1e9) if w<1e-6 else '%.2fum'%(w*1e6)}"
                print(f"  [{i+1}/{len(layers)}] {layer.name}{w_str}  →  {tmp_path.name}")

        if verbose:
            print("SAMP: all layers sent.")
            print("In DS9: Frame > Match > WCS to align all frames.")

    finally:
        client.disconnect()


# ── Convenience: send a .fita file directly ───────────────────────────────────

def send_fita_to_ds9_samp(
    fita_path: str,
    layer_ids: Optional[List[int]] = None,
    **kwargs,
) -> None:
    """
    Load a .fita file and send specified layers (or all) to DS9 via SAMP.

    Parameters
    ----------
    fita_path  : path to the .fita file
    layer_ids  : list of layer IDs to send; None = all layers
    **kwargs   : forwarded to send_to_ds9_samp
    """
    from fita.io import read
    layers = read(str(fita_path))

    if layer_ids is not None:
        layers = [l for l in layers if l.layer_id in layer_ids]

    if not layers:
        raise ValueError(f"No matching layers found in {fita_path}")

    print(f"Loaded {len(layers)} layer(s) from {fita_path}")
    send_to_ds9_samp(layers, **kwargs)


# ── Live SED cursor monitor ───────────────────────────────────────────────────

def monitor_cursor_sed(
    fita_path: str,
    poll_interval_s: float = 0.5,
    max_iterations: int = 0,
) -> None:
    """
    Watch DS9's cursor position via SAMP and print the real-time SED.

    DS9 sends coord.pointAt.sky messages when the cursor moves over the
    image while in crosshair mode (DS9 > Edit > Crosshair).

    Parameters
    ----------
    fita_path       : path to .fita file to extract SED from
    poll_interval_s : seconds between cursor polls (default 0.5)
    max_iterations  : stop after this many iterations; 0 = run until Ctrl-C
    """
    from fita.io import read
    from uranodyne.photometry import stack_photometry

    layers = read(str(fita_path))
    print(f"Loaded {len(layers)} layers from {fita_path}")
    print("Monitoring DS9 cursor.  Press Ctrl-C to stop.")
    print("In DS9: Edit > Crosshair  then move the cursor.\n")

    client = _connect()

    class CursorHandler:
        def __init__(self):
            self.last_ra  = None
            self.last_dec = None

        def receive_call(self, private_key, sender_id, msg_id, mtype, params, extra):
            ra  = params.get("ra")
            dec = params.get("dec")
            if ra is not None and dec is not None:
                self.last_ra  = float(ra)
                self.last_dec = float(dec)
            client.reply(private_key, msg_id, {"samp.status": "samp.ok", "samp.result": {}})

        def receive_notification(self, private_key, sender_id, mtype, params, extra):
            ra  = params.get("ra")
            dec = params.get("dec")
            if ra is not None and dec is not None:
                self.last_ra  = float(ra)
                self.last_dec = float(dec)

        def receive_response(self, *a):
            pass

    handler = CursorHandler()
    client.bind_receive_call("coord.pointAt.sky", handler.receive_call)
    client.bind_receive_notification("coord.pointAt.sky", handler.receive_notification)

    import time

    try:
        n = 0
        while max_iterations == 0 or n < max_iterations:
            time.sleep(poll_interval_s)
            n += 1
            if handler.last_ra is None:
                continue

            ra, dec = handler.last_ra, handler.last_dec

            # find pixel in first layer with WCS
            wcs_layer = next((l for l in layers if l.wcs is not None), None)
            if wcs_layer is None:
                continue

            try:
                from astropy.coordinates import SkyCoord
                import astropy.units as u
                coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
                px, py = wcs_layer.wcs.world_to_pixel(coord)
                px, py = int(round(float(px))), int(round(float(py)))
            except Exception:
                continue

            results = stack_photometry(layers, float(px), float(py),
                                       aperture_r=3.0, snr_threshold=2.0)
            if not results:
                continue

            print(f"\nCursor: RA={ra:.4f}  Dec={dec:.4f}  pix=({px},{py})")
            print(f"  {'Wave':>9}  {'Flux (Jy)':>12}  {'SNR':>6}  Layer")
            for r in results:
                w = r.wave_m
                ws = (f"{w*1e9:.0f}nm" if w < 1e-6 else f"{w*1e6:.2f}um") if w else "  ?"
                print(f"  {ws:>9}  {r.flux_jy:>12.4e}  {r.snr:>6.1f}  {r.layer_name}")

    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        client.disconnect()
