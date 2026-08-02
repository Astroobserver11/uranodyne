"""
IrenBLink — the main URANODYNE data reduction pipeline.

Orchestrates the full chain:
  fetch → reproject → register → balance → compose → save

IrenBLink data products (per the URANODYNE spec)
-------------------------------------------------
RAB+    : (DSS2_Red, avg(DSS2R, DSS2B), DSS2_Blue) + luminance alpha
          The asymmetric mean in G channel provides a warm-neutral midtone
          that preserves both nebular Hα (red) and reflection/scattering (blue).

WISE_SHORT: (W2, alpha_derived, W1) — stellar photospheres and hot dust
WISE_LONG : (W4, alpha_derived, W3) — cold dust, PAH emission, HII regions
2MASS_JHK : (J, H, K)              — stellar populations, dust penetration
FULL_STACK: all layers composited via blend modes in the FITA format

Usage
-----
    from fita.pipeline.irenblink import IrenBLink

    ib = IrenBLink(ra_deg=83.82, dec_deg=-5.39, radius_arcmin=20.0)
    ib.fetch()
    ib.reproject()
    ib.register()
    ib.compose()
    ib.save("orion_nebula.fita")
    ib.export_products("orion_nebula_products/")
"""

from __future__ import annotations
import warnings
from pathlib import Path
from typing import List, Optional, Dict

import numpy as np

from fita.layer import FITALayer
from fita.cube import FITACube
from fita.spec import BLEND_ADD, BLEND_SCREEN, BLEND_NORMAL, BLEND_MULTIPLY, BLEND_OVERLAY
from .surveys import (
    ALL_SURVEYS, IRENB_PRESETS,
    DSS1_RED, DSS1_BLUE, DSS2_RED, DSS2_BLUE, DSS2_IR,
    TWOMASS_J, TWOMASS_H, TWOMASS_K,
    WISE_W1, WISE_W2, WISE_W3, WISE_W4,
)


class IrenBLink:
    """
    Full IrenBLink data reduction and compositing pipeline.

    Parameters
    ----------
    ra_deg, dec_deg : field centre (J2000)
    radius_arcmin   : cutout half-width
    pixels          : SkyView fetch pixel size
    pixel_scale     : output reproject pixel scale (arcsec/pixel)
    cache_dir       : directory for SkyView cache (or set FITA_SKYVIEW_CACHE env var)
    preset          : which survey set to fetch (default 'IRENB_FULL')
    """

    def __init__(
        self,
        ra_deg:        float,
        dec_deg:       float,
        radius_arcmin: float,
        pixels:        int   = 600,
        pixel_scale:   float = 1.0,
        cache_dir:     Optional[str] = None,
        preset:        str   = "IRENB_FULL",
        verbose:       bool  = True,
    ):
        self.ra_deg        = ra_deg
        self.dec_deg       = dec_deg
        self.radius_arcmin = radius_arcmin
        self.pixels        = pixels
        self.pixel_scale   = pixel_scale
        self.preset        = preset
        self.verbose       = verbose

        if cache_dir:
            import os
            os.environ["FITA_SKYVIEW_CACHE"] = str(cache_dir)

        self.raw_layers:        List[FITALayer] = []
        self.reprojected_layers: List[FITALayer] = []
        self.registered_layers:  List[FITALayer] = []
        self.cube: Optional[FITACube] = None

    # ── Step 1: Fetch ─────────────────────────────────────────────────────────

    def fetch(self, preset: Optional[str] = None) -> "IrenBLink":
        """Download all surveys in the preset via NASA SkyView."""
        from .skyview import fetch_preset
        self.raw_layers = fetch_preset(
            self.ra_deg, self.dec_deg, self.radius_arcmin,
            preset=preset or self.preset,
            pixels=self.pixels,
            calibrate=True,
            verbose=self.verbose,
        )
        return self

    def load_local(self, paths: Dict[str, str]) -> "IrenBLink":
        """
        Load pre-downloaded FITS files instead of fetching from SkyView.

        paths: {'DSS1_RED': '/path/to/dss1r.fits', 'DSS2_RED': ...}
        """
        from astropy.io import fits
        from astropy.wcs import WCS
        layers = []
        for i, (key, path) in enumerate(paths.items()):
            survey = ALL_SURVEYS.get(key.upper())
            if survey is None:
                warnings.warn(f"Unknown survey key {key!r} — skipping")
                continue
            with fits.open(path) as hdul:
                data = hdul[0].data.astype(np.float32)
                hdr  = hdul[0].header
                wcs  = WCS(hdr)
            layer = FITALayer.from_array(
                data, layer_id=i+1, name=key,
                wave_cval=survey.wave_cval_m, wave_bwid=survey.wave_bwid_m,
                wcs=wcs,
            )
            layer.extra_header["EPOCH"]    = survey.epoch_mjd
            layer.extra_header["IRENBCHAN"]= survey.irenb_channel
            layer.extra_header["SURVEY"]   = survey.skyview_name
            layers.append(layer)
        self.raw_layers = sorted(layers, key=lambda l: l.wave_cval or 0)
        return self

    # ── Step 2: Reproject ─────────────────────────────────────────────────────

    def reproject(self) -> "IrenBLink":
        """Reproject all fetched layers to a common 1 arcsec/pix TAN grid."""
        from .reproject import reproject_stack
        if not self.raw_layers:
            raise RuntimeError("Call fetch() first")
        self.reprojected_layers = reproject_stack(
            self.raw_layers,
            ra_deg=self.ra_deg, dec_deg=self.dec_deg,
            radius_arcmin=self.radius_arcmin,
            pixel_scale_arcsec=self.pixel_scale,
            verbose=self.verbose,
        )
        return self

    # ── Step 3: Register ──────────────────────────────────────────────────────

    def register(self) -> "IrenBLink":
        """Sub-pixel register all layers to 2MASS PSC astrometry."""
        from .register import register_stack
        src = self.reprojected_layers or self.raw_layers
        if not src:
            raise RuntimeError("Call fetch() then reproject() first")
        self.registered_layers = register_stack(
            src,
            ref_ra_deg=self.ra_deg, ref_dec_deg=self.dec_deg,
            radius_arcmin=self.radius_arcmin,
            verbose=self.verbose,
        )
        return self

    # ── Step 4: Balance plates ────────────────────────────────────────────────

    def _balance_pair(self, a: FITALayer, b: FITALayer) -> FITALayer:
        """
        Scale layer b so its median background matches layer a.
        Corrects for emulsion speed / exposure differences between plates.
        """
        va = a.flux_data[np.isfinite(a.flux_data)]
        vb = b.flux_data[np.isfinite(b.flux_data)]
        if va.size == 0 or vb.size == 0:
            return b
        med_a = float(np.median(va))
        med_b = float(np.median(vb))
        if med_b == 0:
            return b
        scale = med_a / med_b
        balanced = FITALayer.from_array(
            b.flux_data * scale,
            layer_id=b.layer_id, name=b.name,
            wave_cval=b.wave_cval, wave_bwid=b.wave_bwid,
            blend_mode=b.blend_mode, opacity=b.opacity,
            xoffset=b.xoffset, yoffset=b.yoffset,
            wcs=b.wcs,
        )
        balanced.extra_header = dict(b.extra_header)
        balanced.extra_header["BAL_SCALE"] = round(scale, 6)
        return balanced

    # ── Step 5: Compose ───────────────────────────────────────────────────────

    def compose(self) -> "IrenBLink":
        """
        Assign IrenBLink blend modes to each layer and build the FITACube.

        Blend mode assignment (from URANODYNE spec):
          DSS optical  → ADD   (accumulate emission)
          2MASS NIR    → SCREEN (reveal embedded population)
          WISE short   → SCREEN (hot dust overlay)
          WISE long    → ADD   (cold dust / HII)
          UV           → MULTIPLY (absorption/scattering)
        """
        src = self.registered_layers or self.reprojected_layers or self.raw_layers
        if not src:
            raise RuntimeError("Call fetch() first")

        channel_blend = {
            "R":   BLEND_ADD,
            "G":   BLEND_ADD,
            "B":   BLEND_ADD,
            "IR":  BLEND_SCREEN,
            "J":   BLEND_SCREEN,
            "H":   BLEND_SCREEN,
            "K":   BLEND_SCREEN,
            "W1":  BLEND_SCREEN,
            "W2":  BLEND_SCREEN,
            "W3":  BLEND_ADD,
            "W4":  BLEND_ADD,
            "UV":  BLEND_MULTIPLY,
            "UV2": BLEND_MULTIPLY,
        }

        for layer in src:
            chan = layer.extra_header.get("IRENBCHAN", "R")
            layer.blend_mode = channel_blend.get(chan, BLEND_NORMAL)

        self.cube = FITACube(
            layers=src,
            bunit="Jy",
        )
        self.cube.meta["FIELD_RA"]  = self.ra_deg
        self.cube.meta["FIELD_DEC"] = self.dec_deg
        self.cube.meta["FIELD_R"]   = self.radius_arcmin
        self.cube.meta["PRESET"]    = self.preset

        if self.verbose:
            print(f"\nComposed FITACube: {self.cube}")
        return self

    # ── Step 6: Save ──────────────────────────────────────────────────────────

    def save(self, path: str | Path) -> "IrenBLink":
        if self.cube is None:
            self.compose()
        self.cube.save(path)
        if self.verbose:
            print(f"Saved: {path}")
        return self

    # ── Export data products ──────────────────────────────────────────────────

    def export_products(
        self,
        out_dir: str | Path,
        make_rab_plus: bool = True,
        make_wise:     bool = True,
        make_2mass:    bool = True,
        make_blink:    bool = True,
        make_animation: bool = True,
        make_sed:       bool = True,
        ra_sed: Optional[float] = None,
        dec_sed: Optional[float] = None,
    ) -> None:
        """
        Export all standard IrenBLink data products to out_dir.

        Products:
          starforming.fita         — full FITA stack
          rab_plus.png             — RAB+ composite (DSS optical)
          wise_short.png           — WISE W1/W2 composite
          wise_long.png            — WISE W3/W4 composite
          twomass_jhk.png          — 2MASS JHK composite
          blink_dss_r.fita         — DSS1+DSS2 Red blink cube
          sed_field_centre.xlsx    — SED at field centre
          wavelength_tour.gif      — animated wavelength tour
        """
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            _MPL = True
        except ImportError:
            _MPL = False

        out_dir = Path(out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)

        src = self.registered_layers or self.reprojected_layers or self.raw_layers

        def _get_layers(*keys):
            return [l for l in src
                    if any(k.upper() in l.name.upper() for k in keys)]

        # ── RAB+ composite ────────────────────────────────────────────────────
        if make_rab_plus and _MPL:
            r_layers = _get_layers("DSS2_RED", "DSS1_RED")
            b_layers = _get_layers("DSS2_BLUE", "DSS1_BLUE")
            if r_layers and b_layers:
                from fita.flux import normalise, stretch as fstretch
                def _disp(l):
                    fmin = l.flux_min or float(np.nanmin(l.flux_data))
                    fmax = l.flux_max or float(np.nanmax(l.flux_data))
                    return fstretch(normalise(l.flux_data, fmin, fmax), "asinh")

                r = _disp(r_layers[0])
                b = _disp(b_layers[0])
                # RAB+ formula: G = mean(R, B)
                g = np.clip((r + b) / 2.0, 0, 1)
                rgb = np.stack([r, g, b], axis=-1)
                fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
                ax.imshow(rgb, origin="lower")
                ax.set_title("IrenBLink RAB+ (DSS optical composite)", fontsize=11)
                ax.axis("off")
                fig.savefig(out_dir / "rab_plus.png", bbox_inches="tight", dpi=150)
                plt.close(fig)
                if self.verbose:
                    print(f"  RAB+ saved: {out_dir / 'rab_plus.png'}")

        # ── WISE composites ───────────────────────────────────────────────────
        if make_wise and _MPL:
            for label, k1, k2 in [("wise_short", "WISE_W2", "WISE_W1"),
                                    ("wise_long",  "WISE_W4", "WISE_W3")]:
                la = _get_layers(k1)
                lb = _get_layers(k2)
                if la and lb:
                    from fita.flux import normalise, stretch as fstretch
                    def _disp(l):
                        fmin = l.flux_min or float(np.nanmin(l.flux_data))
                        fmax = l.flux_max or float(np.nanmax(l.flux_data))
                        return fstretch(normalise(l.flux_data, fmin, fmax), "asinh")
                    r = _disp(la[0]); b = _disp(lb[0])
                    g = la[0].alpha_float  # alpha channel as mid channel
                    rgb = np.stack([
                        np.clip(r, 0, 1),
                        np.clip(g, 0, 1),
                        np.clip(b, 0, 1)
                    ], axis=-1)
                    fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
                    ax.imshow(rgb, origin="lower")
                    ax.set_title(f"IrenBLink {label.replace('_', ' ').upper()}", fontsize=11)
                    ax.axis("off")
                    fig.savefig(out_dir / f"{label}.png", bbox_inches="tight", dpi=150)
                    plt.close(fig)
                    if self.verbose:
                        print(f"  {label} saved")

        # ── 2MASS JHK composite ───────────────────────────────────────────────
        if make_2mass and _MPL:
            j_layers = _get_layers("TWOMASS_J", "2MASS_J")
            h_layers = _get_layers("TWOMASS_H", "2MASS_H")
            k_layers = _get_layers("TWOMASS_K", "2MASS_K")
            if j_layers and h_layers and k_layers:
                from fita.flux import normalise, stretch as fstretch
                def _disp_nir(l):
                    fmin = l.flux_min if l.flux_min is not None else float(np.nanmin(l.flux_data))
                    fmax = l.flux_max if l.flux_max is not None else float(np.nanmax(l.flux_data))
                    return fstretch(normalise(l.flux_data, fmin, fmax), "asinh")
                r = _disp_nir(k_layers[0])   # K  -> red  (longest wavelength)
                g = _disp_nir(h_layers[0])   # H  -> green
                b = _disp_nir(j_layers[0])   # J  -> blue
                rgb = np.stack([np.clip(r, 0, 1),
                                np.clip(g, 0, 1),
                                np.clip(b, 0, 1)], axis=-1)
                fig, ax = plt.subplots(figsize=(8, 8), dpi=150)
                ax.imshow(rgb, origin="lower")
                ax.set_title("IrenBLink 2MASS JHK (K=R, H=G, J=B)", fontsize=11)
                ax.axis("off")
                fig.savefig(out_dir / "twomass_jhk.png",
                            bbox_inches="tight", dpi=150)
                plt.close(fig)
                if self.verbose:
                    print(f"  2MASS JHK saved: {out_dir / 'twomass_jhk.png'}")

        # ── DSS blink cube ────────────────────────────────────────────────────
        if make_blink:
            blink_layers = _get_layers("DSS1_RED", "DSS2_RED")
            if len(blink_layers) >= 2:
                from .blink import build_blink_cube
                from fita.io import write
                blink = build_blink_cube(blink_layers)
                write(str(out_dir / "blink_dss_r.fita"), blink)
                if self.verbose:
                    print(f"  DSS blink cube saved")

        # ── Animated tour ─────────────────────────────────────────────────────
        if make_animation and _MPL and self.cube:
            try:
                from uranodyne.export import animate_stack
                animate_stack(
                    self.cube,
                    out_path=str(out_dir / "wavelength_tour.mp4"),
                    mode="wavelength", fps=3, dpi=100,
                )
            except Exception as e:
                warnings.warn(f"Animation export failed: {e}")

        # ── SED at a sky position ─────────────────────────────────────────────
        if make_sed and self.cube:
            try:
                from uranodyne.sed_analysis import DualSED, export_sed_xlsx
                from uranodyne.export import plot_dual_sed
                # use field centre in pixel coords
                cx = self.cube.canvas_w // 2
                cy = self.cube.canvas_h // 2
                sed = DualSED.from_layers(self.cube.layers, px=cx, py=cy)
                export_sed_xlsx(sed, str(out_dir / "sed_field_centre.xlsx"),
                                include_histogram=True, layers=self.cube.layers)
                if _MPL:
                    plot_dual_sed(sed, layers=self.cube.layers,
                                  save_path=str(out_dir / "sed_field_centre.png"))
                if self.verbose:
                    print(f"  SED products saved")
            except Exception as e:
                warnings.warn(f"SED export failed: {e}")

        if self.verbose:
            print(f"\nAll IrenBLink products in: {out_dir.resolve()}")
