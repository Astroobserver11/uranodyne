"""
FITA SED analysis — dual representation, surface photometry histograms,
cumulative FITS header, and per-pixel SED extraction.

The dual SED representation
----------------------------
For every wavelength point the FITA stack presents TWO co-registered quantities:

  1. Display luminosity L_disp [0-1]
       = alpha-stretched, display-normalised value at the pixel
       = what the viewer's eye receives after blend-mode compositing
       CHARACTERISES: visual appearance, contrast, morphology

  2. Physical energy flux F_phys [Jy or erg/s/cm²/Hz]
       = raw calibrated detector value, independent of any display choice
       CHARACTERISES: actual photon energy recorded by the instrument

These are stored separately in every FITALayer (flux_data vs alpha_data)
and reported side-by-side in all SED outputs.

Surface photometry histogram
-----------------------------
The histogram of display_luminosity over all pixels of a layer represents
the *luminosity distribution* of the projected emission on the plane of the
sky.  It is the 2-D equivalent of a mass/luminosity function slice.
Combined across wavelengths it characterises the bolometric surface brightness.

Cumulative FITS header
-----------------------
A merged header aggregating provenance from all participating layers is
attached as the FITA PRIMARY HDU and also written as FITA_META.  This
provides a single, self-consistent record of the full multi-wavelength dataset.
"""

from __future__ import annotations
import warnings
from typing import List, Optional, Dict, Any, Tuple

import numpy as np

try:
    from astropy.io import fits
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

from fita.layer import FITALayer
from .photometry import PhotometryResult, SEDPoint, stack_photometry


# ── Dual SED container ────────────────────────────────────────────────────────

class DualSED:
    """
    Holds the dual representation of a SED at a specific (x, y) position.

    Attributes
    ----------
    wave_m        : wavelength array [m], sorted ascending
    flux_phys_jy  : calibrated physical flux [Jy]
    flux_err_jy   : 1-sigma uncertainty [Jy]
    lum_disp      : display luminosity [0-1], same wavelength grid
    upper_limit   : boolean mask — True if flux is an upper limit (SNR < threshold)
    instruments   : list of instrument descriptions per wavelength point
    source_type   : 'POINT' | 'DIFFUSE' | 'UNKNOWN'
    distance_pc   : distance constraint from GAIA (or None)
    """

    def __init__(self):
        self.wave_m:       np.ndarray = np.array([])
        self.flux_phys_jy: np.ndarray = np.array([])
        self.flux_err_jy:  np.ndarray = np.array([])
        self.lum_disp:     np.ndarray = np.array([])
        self.upper_limit:  np.ndarray = np.array([], dtype=bool)
        self.instruments:  List[str]  = []
        self.source_type:  str        = "UNKNOWN"
        self.distance_pc:  Optional[float] = None
        self.px:           int = 0
        self.py:           int = 0

    @classmethod
    def from_layers(
        cls,
        layers: List[FITALayer],
        px: int,
        py: int,
        aperture_r: float = 5.0,
        snr_threshold: float = 3.0,
    ) -> "DualSED":
        """Build a DualSED from a pixel position across all layers."""
        sed = cls()
        sed.px = px
        sed.py = py

        results = stack_photometry(layers, float(px), float(py),
                                   aperture_r=aperture_r,
                                   snr_threshold=snr_threshold)

        waves, phys, errs, disp, ulim, insts = [], [], [], [], [], []

        for r in results:
            if r.wave_m is None:
                continue
            waves.append(r.wave_m)
            phys.append(r.flux_jy)
            errs.append(r.flux_err_jy)
            ulim.append(r.snr < snr_threshold)
            insts.append(r.layer_name)

            # display luminosity at the exact pixel from the layer
            layer = next((l for l in layers if l.layer_id == r.layer_id), None)
            if layer is not None:
                lx = int(px - layer.xoffset)
                ly = int(py - layer.yoffset)
                lh, lw = layer.shape
                if 0 <= lx < lw and 0 <= ly < lh:
                    disp_val = float(layer.alpha_float[ly, lx])
                else:
                    disp_val = 0.0
            else:
                disp_val = 0.0
            disp.append(disp_val)

        sed.wave_m       = np.array(waves)
        sed.flux_phys_jy = np.array(phys)
        sed.flux_err_jy  = np.array(errs)
        sed.lum_disp     = np.array(disp)
        sed.upper_limit  = np.array(ulim, dtype=bool)
        sed.instruments  = insts

        if results:
            from collections import Counter
            types = Counter(r.source_type for r in results)
            sed.source_type = types.most_common(1)[0][0]

        return sed

    def to_dict(self) -> Dict:
        return {
            "px": self.px, "py": self.py,
            "source_type": self.source_type,
            "distance_pc": self.distance_pc,
            "wave_m":       self.wave_m.tolist(),
            "flux_phys_jy": self.flux_phys_jy.tolist(),
            "flux_err_jy":  self.flux_err_jy.tolist(),
            "lum_disp":     self.lum_disp.tolist(),
            "upper_limit":  self.upper_limit.tolist(),
            "instruments":  self.instruments,
        }


# ── Surface photometry histograms ─────────────────────────────────────────────

def luminosity_histogram(
    layer: FITALayer,
    n_bins: int = 256,
    mask: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Compute the surface luminosity histogram of a layer.

    Returns (bin_edges_disp, counts_disp, bin_edges_flux, counts_flux)
    Bins span [0,1] for display luminosity and [flux_min, flux_max] for physical.
    """
    alpha_flat = layer.alpha_float.ravel()
    flux_flat  = layer.flux_data.ravel()

    if mask is not None:
        m = mask.ravel().astype(bool)
        alpha_flat = alpha_flat[m]
        flux_flat  = flux_flat[m]

    valid = np.isfinite(flux_flat)
    alpha_flat = alpha_flat[valid]
    flux_flat  = flux_flat[valid]

    h_disp,  be_disp  = np.histogram(alpha_flat, bins=n_bins, range=(0, 1))
    fmin = layer.flux_min if layer.flux_min is not None else float(np.nanmin(flux_flat))
    fmax = layer.flux_max if layer.flux_max is not None else float(np.nanmax(flux_flat))
    h_flux,  be_flux  = np.histogram(flux_flat,  bins=n_bins, range=(fmin, fmax))

    return be_disp, h_disp, be_flux, h_flux


def bolometric_surface_histogram(
    layers: List[FITALayer],
    n_bins: int = 256,
    wavelength_weights: Optional[np.ndarray] = None,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Weighted sum of display luminosity histograms across all layers.
    Optional wavelength_weights allows a bolometric weighting (e.g. ∝ bandwidth).

    Returns (bin_edges, cumulative_histogram).
    """
    cumulative = np.zeros(n_bins, dtype=np.float64)

    for i, layer in enumerate(layers):
        if not layer.visible:
            continue
        be, h, _, _ = luminosity_histogram(layer, n_bins)
        w = float(wavelength_weights[i]) if wavelength_weights is not None else 1.0
        cumulative += h.astype(np.float64) * w

    bin_centres = (be[:-1] + be[1:]) / 2.0
    return bin_centres, cumulative


# ── Cumulative FITS header ────────────────────────────────────────────────────

def build_cumulative_header(layers: List[FITALayer]) -> Any:
    """
    Build a single FITS Header aggregating provenance from all layers.

    Strategy:
      - Keywords present and equal in ALL layers → kept with value
      - Keywords present but differing → kept with value = 'MULTI'
      - Per-layer unique info → stored as HIERARCH FITA_L<id>_KEY
    """
    if not _ASTROPY:
        raise ImportError("pip install astropy")

    hdr = fits.Header()
    hdr["COMMENT"] = "FITA cumulative provenance header"
    hdr["COMMENT"] = f"Aggregated from {len(layers)} layers"

    # collect all unique keys across layers
    all_keys: Dict[str, list] = {}
    for layer in layers:
        for k, v in layer.extra_header.items():
            all_keys.setdefault(k, []).append(v)

    for key, vals in all_keys.items():
        try:
            if len(set(str(v) for v in vals)) == 1:
                hdr[key] = vals[0]
            else:
                hdr[key] = "MULTI"
        except Exception:
            pass

    # per-layer wavelength index
    for layer in layers:
        prefix = f"FITA_L{layer.layer_id:04d}"
        try:
            if layer.wave_cval:
                hdr.set(f"{prefix}_W", layer.wave_cval,
                        f"Layer {layer.layer_id} wavelength [m]")
            hdr.set(f"{prefix}_N", layer.name[:30],
                    f"Layer {layer.layer_id} name")
        except Exception:
            pass

    # wavelength coverage
    waves = [l.wave_cval for l in layers if l.wave_cval]
    if waves:
        hdr["EM_MIN"] = min(waves)
        hdr["EM_MAX"] = max(waves)
        hdr["EM_NL"]  = len(waves)

    return hdr


# ── SED export to Excel ───────────────────────────────────────────────────────

def export_sed_xlsx(
    sed: DualSED,
    path: str,
    include_histogram: bool = True,
    layers: Optional[List[FITALayer]] = None,
) -> None:
    """
    Export a DualSED (and optionally surface histograms) to an Excel workbook.

    Requires: pip install openpyxl
    """
    try:
        import openpyxl
        from openpyxl.chart import LineChart, Reference, BarChart
        from openpyxl.utils import get_column_letter
    except ImportError:
        raise ImportError("pip install openpyxl for Excel export")

    wb = openpyxl.Workbook()

    # ── Sheet 1: SED data ────────────────────────────────────────────────────
    ws = wb.active
    ws.title = "SED"
    headers = [
        "Wavelength (m)", "Wavelength (um)", "Freq (GHz)",
        "Flux_phys (Jy)", "Flux_err (Jy)",
        "Lum_display [0-1]", "Upper_limit", "Instrument"
    ]
    ws.append(headers)
    for h in headers:
        ws.cell(row=1, column=headers.index(h)+1).font = openpyxl.styles.Font(bold=True)

    c_ms = 2.997924e8
    for i in range(len(sed.wave_m)):
        lam  = sed.wave_m[i]
        ws.append([
            float(lam),
            float(lam * 1e6),
            float(c_ms / lam / 1e9) if lam > 0 else 0,
            float(sed.flux_phys_jy[i]),
            float(sed.flux_err_jy[i]),
            float(sed.lum_disp[i]),
            bool(sed.upper_limit[i]),
            sed.instruments[i] if i < len(sed.instruments) else "",
        ])

    # SED chart (physical flux vs wavelength)
    chart = LineChart()
    chart.title = f"SED — pixel ({sed.px}, {sed.py})"
    chart.style = 10
    chart.y_axis.title = "Flux (Jy)"
    chart.x_axis.title = "Wavelength (um)"
    n = len(sed.wave_m) + 1
    flux_ref = Reference(ws, min_col=4, min_row=1, max_row=n)
    lam_ref  = Reference(ws, min_col=2, min_row=2, max_row=n)
    chart.add_data(flux_ref, titles_from_data=True)
    chart.set_categories(lam_ref)
    ws.add_chart(chart, "J2")

    # ── Sheet 2: Dual representation ────────────────────────────────────────
    ws2 = wb.create_sheet("Dual_Representation")
    ws2.append(["Wavelength (um)", "Flux_phys_norm [0-1]", "Lum_display [0-1]"])
    if len(sed.flux_phys_jy) > 0:
        fmax = np.nanmax(np.abs(sed.flux_phys_jy))
        if fmax == 0:
            fmax = 1.0
        for i in range(len(sed.wave_m)):
            ws2.append([
                float(sed.wave_m[i] * 1e6),
                float(sed.flux_phys_jy[i] / fmax),
                float(sed.lum_disp[i]),
            ])
        chart2 = LineChart()
        chart2.title = "Dual: Normalised Flux vs Display Luminosity"
        chart2.style = 10
        n2 = len(sed.wave_m) + 1
        phys_ref = Reference(ws2, min_col=2, min_row=1, max_row=n2)
        disp_ref = Reference(ws2, min_col=3, min_row=1, max_row=n2)
        lam2_ref = Reference(ws2, min_col=1, min_row=2, max_row=n2)
        chart2.add_data(phys_ref, titles_from_data=True)
        chart2.add_data(disp_ref, titles_from_data=True)
        chart2.set_categories(lam2_ref)
        ws2.add_chart(chart2, "F2")

    # ── Sheet 3: Surface histograms ──────────────────────────────────────────
    if include_histogram and layers:
        ws3 = wb.create_sheet("Surface_Histograms")
        ws3.append(["Layer", "Wave (um)", "Lum_bin_centre", "Disp_count",
                    "Flux_bin_centre", "Flux_count"])
        for layer in layers:
            if not layer.visible or layer.wave_cval is None:
                continue
            be, hd, bf, hf = luminosity_histogram(layer, n_bins=64)
            bc_d = (be[:-1] + be[1:]) / 2
            bc_f = (bf[:-1] + bf[1:]) / 2
            for j in range(len(bc_d)):
                ws3.append([
                    layer.name,
                    float(layer.wave_cval * 1e6),
                    float(bc_d[j]), int(hd[j]),
                    float(bc_f[j]), int(hf[j]),
                ])

    wb.save(str(path))
    print(f"SED exported to Excel: {path}")
