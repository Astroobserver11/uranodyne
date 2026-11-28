#!/usr/bin/env python3
"""
spherex_linemap.py — SPHEREx ice/PAH line-map driver scaffold (MWVO).

Reproduces the Hora et al. (2026, arXiv:2603.12390) per-exposure method:
  discover L2 -> per-pixel peak-wavelength slice -> per-frame reproject
  -> sigma-clipped mosaic -> continuum-subtract / optical-depth.

Skill v2 (2026-11): DR1 discovery is wired (collection spherex_dr1). L2
HDU/keyword names and flag bits are carried over from the Quick Releases and
must be confirmed on the first DR1 file (references/dr1_changes.md). The full
implementation lives in uranodyne/pipeline/irsa.py. The logic
that is easy to get wrong — the two-mask background rule, the over-mask fallback,
per-frame reprojection, and the banding honesty flag — is implemented here so it
is not reinvented per target.

Dependencies: numpy, astropy, reproject, astroquery (and pyvo for TAP/SIA2).
Guardrails (see SKILL.md): do not recalibrate L2; report uncorrected tau as
uncorrected; work in Galactic (l,b) for ISM targets; show coverage gaps honestly.
"""

from __future__ import annotations
import numpy as np

# ----------------------------------------------------------------------------
# L2 flag-bit definitions (from SPIFF single_fit.py; IRSA-Helpdesk-recommended).
# See references/masking.md. Bit positions are into a uint32 flag plane.
# ----------------------------------------------------------------------------
MP = {
    "OVERFLOW": 1, "SUR_ERROR": 2, "NONFUNC": 6, "DICHROIC": 7,
    "MISSING_DATA": 9, "HOT": 10, "COLD": 11, "FULLSAMPLE": 12,
    "PHANMISS": 14, "NONLINEAR": 15, "PERSIST": 17, "OUTLIER": 19,
    "SOURCE": 21, "TRANSIENT": 0,
    # DR1 artifact bits (live-verified 2026-11-28; read MSKNnnnn keys per file)
    "CROSSTALK": 20, "GHOST": 22, "GHOST_FPA": 23, "GHOST_EXT": 24, "STREAK": 25,
    "BLOOM": 26, "SNOWBALL": 27, "HALO": 28,
}
def _bit(n: int) -> int: return 1 << int(n)

# Fit / signal mask: detector-untrustworthy pixels only. KEEPS source flux.
BAD_BITS = (_bit(MP["SUR_ERROR"]) | _bit(MP["NONFUNC"]) | _bit(MP["MISSING_DATA"])
            | _bit(MP["HOT"]) | _bit(MP["COLD"]) | _bit(MP["NONLINEAR"])
            | _bit(MP["PERSIST"]))

# Background mask: also REMOVES source flux + outliers so the median is not
# pulled up (over-subtraction guard).
ARTIFACT_BITS = 0
for _n in ("CROSSTALK", "GHOST", "GHOST_FPA", "GHOST_EXT", "STREAK", "BLOOM",
           "SNOWBALL", "HALO"):
    ARTIFACT_BITS |= _bit(MP[_n])
BAD_BITS = BAD_BITS | ARTIFACT_BITS   # false light: exclude from fits too

BAD_BITS_BCG = (BAD_BITS | _bit(MP["OVERFLOW"]) | _bit(MP["TRANSIENT"])
                | _bit(MP["SOURCE"]) | _bit(MP["OUTLIER"]))


def make_masks(flags: np.ndarray):
    """Return (fit_mask, bkg_mask) boolean arrays; True = masked/excluded."""
    f = flags.astype(np.uint32)
    return (f & BAD_BITS) != 0, (f & BAD_BITS_BCG) != 0


def background_median(image: np.ndarray, bkg_mask: np.ndarray) -> float:
    """Local background with the mandatory over-mask fallback (references/masking.md).

    In crowded/extended nebular fields the official masks can remove every clean
    pixel; when that happens, drop flag masking and keep only the finite
    requirement rather than returning NaN.
    """
    finite = np.isfinite(image)
    good = finite & ~bkg_mask
    if good.sum() == 0:                       # over-masked -> fallback
        good = finite
    if good.sum() == 0:
        return np.nan
    return float(np.nanmedian(image[good]))


# ----------------------------------------------------------------------------
# Stage 1 — discovery (DR1 default; see references/retrieval.md, dr1_changes.md)
# ----------------------------------------------------------------------------
COLLECTION_DR1 = "spherex_dr1"        # L2 images, Data Release 1   [confirmed]
COLLECTION_CUBE = "spherex_dr1_cube"  # all-sky cube, quick-look only [confirmed]
COLLECTION_QR3 = "spherex_qr3"        # QR2 is no longer served (2026-11-28)


def discover_l2(l_deg, b_deg, box_deg, collection=COLLECTION_DR1):
    """Return the SIA2 table of L2 images overlapping a Galactic (l, b) box.

    Queries a circle circumscribing the box. Never mix collections (DR1 vs QR)
    in one mosaic. Each row's ``access_url`` can take an IRSA cutout suffix
    ``?center=<ra>,<dec>&size=<deg>``.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.ipac.irsa import Irsa

    c = SkyCoord(l=l_deg * u.deg, b=b_deg * u.deg, frame="galactic").icrs
    radius = (box_deg / 2.0) * np.sqrt(2.0) * u.deg
    return Irsa.query_sia(pos=(c, radius), collection=collection)


def wavelength_map_um(hdul, header, shape):
    """Per-pixel centre wavelength (um) from the alternate spectral WCS key='W'.

    astropy normalises WAVE axes to metres, so convert with the WCS's own unit.
    Returns None rather than guessing if the spectral WCS cannot be evaluated.
    """
    import astropy.units as u
    from astropy.wcs import WCS
    try:
        w = WCS(header, fobj=hdul, key="W")
        w.sip = None   # SIP is a sky distortion; the lambda table is per detector pixel
        yy, xx = np.mgrid[0:shape[0], 0:shape[1]]
        lam = np.asarray(w.pixel_to_world_values(xx.ravel(), yy.ravel())[0]).reshape(shape)
        return (lam * u.Unit(w.wcs.cunit[0] or "m")).to_value(u.um)
    except Exception:
        return None


# ----------------------------------------------------------------------------
# Stage 3 — per-pixel peak-wavelength slicing
# ----------------------------------------------------------------------------
def slice_by_peak_wavelength(image, peak_wl_um, wl_lo, wl_hi):
    """Keep pixels whose peak-transmission wavelength is in [wl_lo, wl_hi].

    peak_wl_um is the per-pixel center-wavelength array for this frame (from the
    LVF solution / header). Returns a masked copy (out-of-range -> NaN). Record
    the retained center wavelengths upstream for banding assessment.
    """
    out = np.array(image, dtype=float, copy=True)
    keep = np.isfinite(peak_wl_um) & (peak_wl_um >= wl_lo) & (peak_wl_um <= wl_hi)
    out[~keep] = np.nan
    return out


# ----------------------------------------------------------------------------
# Stage 2+5 — per-frame reproject then sigma-clipped mosaic
# ----------------------------------------------------------------------------
def reproject_frame(frame_data, frame_wcs, target_wcs, shape_out):
    """Reproject ONE frame onto the target grid. Never stack naively — SPHEREx
    frames carry a ~180deg rotation + shear (references/frame_ordering.md).
    """
    from reproject import reproject_interp
    arr, _ = reproject_interp((frame_data, frame_wcs), target_wcs,
                              shape_out=shape_out)
    return arr


def mosaic_sigma_clip(stack: np.ndarray, sigma: float = 3.0) -> np.ndarray:
    """Average a stack (N, ny, nx) of reprojected slices per pixel, sigma-rejecting
    where >=3 samples exist (CRs, satellite tracks, dead pixels). Pixels with <3
    samples are plain nanmean (and may be single-coverage — show, don't hide).
    """
    from astropy.stats import sigma_clip
    n_valid = np.sum(np.isfinite(stack), axis=0)
    out = np.full(stack.shape[1:], np.nan, dtype=float)
    plain = n_valid > 0
    out[plain] = np.nanmean(stack, axis=0)[plain]
    rej = n_valid >= 3
    if rej.any():
        clipped = sigma_clip(stack, sigma=sigma, axis=0, masked=True)
        out[rej] = np.nanmean(clipped.filled(np.nan), axis=0)[rej]
    return out


# ----------------------------------------------------------------------------
# Stage 5 — combine mosaics into feature maps
# ----------------------------------------------------------------------------
def optical_depth(line_mosaic, cont_lo_mosaic, cont_hi_mosaic,
                  wl_line, wl_lo, wl_hi):
    """tau = ln(F_cont / F_line), continuum linearly interpolated to the line.

    Returns (tau, uncorrected_flag=True). tau is UNDERESTIMATED where peak tau ~1+
    (foreground-contamination ceiling, references/tau_maps.md) and for narrow
    CO2/CO lines without the (public-data-unavailable) banding correction. Always
    surface uncorrected=True to the caller.
    """
    frac = (wl_line - wl_lo) / (wl_hi - wl_lo)
    cont = cont_lo_mosaic + frac * (cont_hi_mosaic - cont_lo_mosaic)
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.log(cont / line_mosaic)
    return tau, True  # uncorrected


def emission_map(line_mosaic, cont_lo_mosaic, cont_hi_mosaic,
                 wl_line, wl_lo, wl_hi):
    """Continuum-subtracted line emission (PAH/Bra/H2). Banding caveat applies."""
    frac = (wl_line - wl_lo) / (wl_hi - wl_lo)
    cont = cont_lo_mosaic + frac * (cont_hi_mosaic - cont_lo_mosaic)
    return line_mosaic - cont, True  # uncorrected


# ----------------------------------------------------------------------------
# Feature range presets (references/wavelength_ranges.md). Edit per target.
# FEATURES = Hora/QR2 wide ranges; FEATURES_DR1_NARROW below = DR1 default.
# (line_center_um, cont_lo_um, cont_hi_um, line_lo_um, line_hi_um)
# ----------------------------------------------------------------------------
FEATURES = {
    "H2O":  dict(line=3.05, cont_lo=2.70, cont_hi=3.60, band=(2.80, 3.20), kind="tau"),
    "CO2":  dict(line=4.27, cont_lo=4.05, cont_hi=4.45, band=(4.20, 4.34), kind="tau"),
    "CO":   dict(line=4.67, cont_lo=4.50, cont_hi=4.85, band=(4.60, 4.74), kind="tau"),
    "PAH":  dict(line=3.28, cont_lo=2.77, cont_hi=3.85, band=(3.24, 3.34), kind="emis"),
    "BrA":  dict(line=4.05, cont_lo=3.90, cont_hi=4.20, band=(4.03, 4.08), kind="emis"),
}
FEATURES_DR1_NARROW = {k: dict(v) for k, v in FEATURES.items()}
for _k, _band in {"H2O": (2.98, 3.12), "CO2": (4.24, 4.30), "CO": (4.64, 4.70),
                  "PAH": (3.26, 3.31)}.items():
    FEATURES_DR1_NARROW[_k]["band"] = _band

# NOTE: continuum anchor wavelengths above are sensible defaults; confirm against
# Hora Table/text and the local spectrum before quoting absolute values.


def main():
    # Example target: LDN 935 (Hora Fig 6), Galactic ~ (l=84.8, b=-1.2).
    # Recommended first reproduction — 3-color + point-source tau, no banding
    # correction needed (see SKILL.md Stage 0).
    print("DR1 discovery wired (discover_l2). Confirm L2 EXTNAMEs/flag bits on the first")
    print("DR1 file, then run per feature in FEATURES_DR1_NARROW. Report tau as UNCORRECTED.")
    print("Full pipeline: uranodyne.pipeline.irsa (python -m uranodyne.pipeline.irsa discover)")


if __name__ == "__main__":
    main()
