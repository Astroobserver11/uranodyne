"""
URANODYNE survey registry.

Defines every survey used by IrenBLink, with:
  - SkyView query name
  - Mean epoch (MJD) for proper-motion time baseline
  - Wavelength / bandpass
  - Pixel scale
  - Which IrenBLink composite channel it feeds

Epoch notes
-----------
DSS1  : POSS-I plates, ~1950-1958 N sky, ~1975-1987 S sky
         We tag individual plates via DATE-OBS if present; fallback = survey mean.
DSS2  : POSS-II plates, ~1987-2000; mean epoch ~1993
2MASS : Jan 1997 – Feb 2001; mean epoch ~1999.5 → MJD 51544
WISE  : WISE: Jan–Aug 2010 (full cryo); NEOWISE ongoing
PanSTARRS: 2010-2014; DR1 mean ~2012
"""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional, List

# Julian epoch → MJD:  MJD = (year - 2000) * 365.25 + 51544.5
_MJD_J2000 = 51544.5
def _ymjd(year: float) -> float:
    return (year - 2000.0) * 365.25 + _MJD_J2000


@dataclass
class Survey:
    key:            str            # internal FITA key
    skyview_name:   str            # SkyView query string
    description:    str
    wave_cval_m:    float          # pivot wavelength [m]
    wave_bwid_m:    float          # bandpass [m]
    pixel_scale_arcsec: float
    psf_fwhm_arcsec: float
    epoch_mjd:      float          # mean epoch
    epoch_range:    tuple          # (mjd_start, mjd_end)
    bunit:          str            # native BUNIT
    instrument_key: str            # maps to calibration DB
    irenb_channel:  str            # 'R'|'G'|'B'|'IR'|'W1'–'W4'|'J'|'H'|'K' etc
    color_hex:      str = "#ffffff" # suggested false-colour in composites


# ── DSS surveys ───────────────────────────────────────────────────────────────
DSS1_RED = Survey(
    key="DSS1_RED", skyview_name="DSS1 Red",
    description="POSS-I Red (103aE + RG610 filter)",
    wave_cval_m=650e-9, wave_bwid_m=100e-9,
    pixel_scale_arcsec=1.7, psf_fwhm_arcsec=3.5,
    epoch_mjd=_ymjd(1955), epoch_range=(_ymjd(1950), _ymjd(1958)),
    bunit="ADU", instrument_key="DSS/POSS1/Red",
    irenb_channel="R", color_hex="#FF4400",
)
DSS1_BLUE = Survey(
    key="DSS1_BLUE", skyview_name="DSS1 Blue",
    description="POSS-I Blue (103aO + GG385 filter)",
    wave_cval_m=420e-9, wave_bwid_m=80e-9,
    pixel_scale_arcsec=1.7, psf_fwhm_arcsec=3.5,
    epoch_mjd=_ymjd(1955), epoch_range=(_ymjd(1950), _ymjd(1958)),
    bunit="ADU", instrument_key="DSS/POSS1/Blue",
    irenb_channel="B", color_hex="#4488FF",
)
DSS2_RED = Survey(
    key="DSS2_RED", skyview_name="DSS2 Red",
    description="POSS-II Red (IIIaF + RG610)",
    wave_cval_m=665e-9, wave_bwid_m=95e-9,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.0,
    epoch_mjd=_ymjd(1993), epoch_range=(_ymjd(1987), _ymjd(2000)),
    bunit="ADU", instrument_key="DSS/POSS2/Red",
    irenb_channel="R", color_hex="#FF6600",
)
DSS2_BLUE = Survey(
    key="DSS2_BLUE", skyview_name="DSS2 Blue",
    description="POSS-II Blue (IIIaJ + GG385)",
    wave_cval_m=440e-9, wave_bwid_m=90e-9,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.0,
    epoch_mjd=_ymjd(1993), epoch_range=(_ymjd(1987), _ymjd(2000)),
    bunit="ADU", instrument_key="DSS/POSS2/Blue",
    irenb_channel="B", color_hex="#2255FF",
)
DSS2_IR = Survey(
    key="DSS2_IR", skyview_name="DSS2 IR",
    description="POSS-II Near-IR (IVN + RG9)",
    wave_cval_m=820e-9, wave_bwid_m=100e-9,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.0,
    epoch_mjd=_ymjd(1993), epoch_range=(_ymjd(1987), _ymjd(2000)),
    bunit="ADU", instrument_key="DSS/POSS2/IR",
    irenb_channel="IR", color_hex="#AA0000",
)

# ── 2MASS surveys ─────────────────────────────────────────────────────────────
TWOMASS_J = Survey(
    key="TWOMASS_J", skyview_name="2MASS-J",
    description="2MASS J-band (1.25 um)",
    wave_cval_m=1.235e-6, wave_bwid_m=0.162e-6,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.8,
    epoch_mjd=_ymjd(1999.5), epoch_range=(_ymjd(1997), _ymjd(2001)),
    bunit="DN", instrument_key="2MASS/J",
    irenb_channel="J", color_hex="#FFCC00",
)
TWOMASS_H = Survey(
    key="TWOMASS_H", skyview_name="2MASS-H",
    description="2MASS H-band (1.65 um)",
    wave_cval_m=1.662e-6, wave_bwid_m=0.251e-6,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.8,
    epoch_mjd=_ymjd(1999.5), epoch_range=(_ymjd(1997), _ymjd(2001)),
    bunit="DN", instrument_key="2MASS/H",
    irenb_channel="H", color_hex="#FF8800",
)
TWOMASS_K = Survey(
    key="TWOMASS_K", skyview_name="2MASS-K",
    description="2MASS Ks-band (2.17 um)",
    wave_cval_m=2.159e-6, wave_bwid_m=0.262e-6,
    pixel_scale_arcsec=1.0, psf_fwhm_arcsec=2.8,
    epoch_mjd=_ymjd(1999.5), epoch_range=(_ymjd(1997), _ymjd(2001)),
    bunit="DN", instrument_key="2MASS/K",
    irenb_channel="K", color_hex="#FF3300",
)

# ── WISE surveys ──────────────────────────────────────────────────────────────
WISE_W1 = Survey(
    key="WISE_W1", skyview_name="WISE 3.4",
    description="WISE W1 (3.4 μm)",
    wave_cval_m=3.368e-6, wave_bwid_m=0.663e-6,
    pixel_scale_arcsec=2.75, psf_fwhm_arcsec=6.1,
    epoch_mjd=_ymjd(2010.5), epoch_range=(_ymjd(2010), _ymjd(2011)),
    bunit="DN", instrument_key="WISE/W1",
    irenb_channel="W1", color_hex="#FFFF00",
)
WISE_W2 = Survey(
    key="WISE_W2", skyview_name="WISE 4.6",
    description="WISE W2 (4.6 μm)",
    wave_cval_m=4.618e-6, wave_bwid_m=1.042e-6,
    pixel_scale_arcsec=2.75, psf_fwhm_arcsec=6.4,
    epoch_mjd=_ymjd(2010.5), epoch_range=(_ymjd(2010), _ymjd(2011)),
    bunit="DN", instrument_key="WISE/W2",
    irenb_channel="W2", color_hex="#FF9900",
)
WISE_W3 = Survey(
    key="WISE_W3", skyview_name="WISE 12",
    description="WISE W3 (12 μm)",
    wave_cval_m=12.082e-6, wave_bwid_m=5.510e-6,
    pixel_scale_arcsec=2.75, psf_fwhm_arcsec=6.5,
    epoch_mjd=_ymjd(2010.5), epoch_range=(_ymjd(2010), _ymjd(2011)),
    bunit="DN", instrument_key="WISE/W3",
    irenb_channel="W3", color_hex="#FF4400",
)
WISE_W4 = Survey(
    key="WISE_W4", skyview_name="WISE 22",
    description="WISE W4 (22 μm)",
    wave_cval_m=22.194e-6, wave_bwid_m=4.101e-6,
    pixel_scale_arcsec=5.5, psf_fwhm_arcsec=12.0,
    epoch_mjd=_ymjd(2010.5), epoch_range=(_ymjd(2010), _ymjd(2011)),
    bunit="DN", instrument_key="WISE/W4",
    irenb_channel="W4", color_hex="#CC0000",
)

# ── PanSTARRS surveys ─────────────────────────────────────────────────────────
PANSTARRS_G = Survey(
    key="PAN_G", skyview_name="PanSTARRS g",
    description="PanSTARRS-1 g-band (481 nm)",
    wave_cval_m=481e-9, wave_bwid_m=112e-9,
    pixel_scale_arcsec=0.25, psf_fwhm_arcsec=1.3,
    epoch_mjd=_ymjd(2012), epoch_range=(_ymjd(2010), _ymjd(2014)),
    bunit="Jy/pixel", instrument_key="PanSTARRS/g",
    irenb_channel="B", color_hex="#0033FF",
)
PANSTARRS_R = Survey(
    key="PAN_R", skyview_name="PanSTARRS r",
    description="PanSTARRS-1 r-band (617 nm)",
    wave_cval_m=617e-9, wave_bwid_m=115e-9,
    pixel_scale_arcsec=0.25, psf_fwhm_arcsec=1.2,
    epoch_mjd=_ymjd(2012), epoch_range=(_ymjd(2010), _ymjd(2014)),
    bunit="Jy/pixel", instrument_key="PanSTARRS/r",
    irenb_channel="R", color_hex="#FF3300",
)

# ── GALEX surveys ─────────────────────────────────────────────────────────────
GALEX_NUV = Survey(
    key="GALEX_NUV", skyview_name="GALEX Near UV",
    description="GALEX NUV (227 nm)",
    wave_cval_m=227e-9, wave_bwid_m=73e-9,
    pixel_scale_arcsec=1.5, psf_fwhm_arcsec=5.3,
    epoch_mjd=_ymjd(2004.5), epoch_range=(_ymjd(2003), _ymjd(2013)),
    bunit="ct/s", instrument_key="GALEX/NUV",
    irenb_channel="UV", color_hex="#9900FF",
)
GALEX_FUV = Survey(
    key="GALEX_FUV", skyview_name="GALEX Far UV",
    description="GALEX FUV (153 nm)",
    wave_cval_m=153e-9, wave_bwid_m=26e-9,
    pixel_scale_arcsec=1.5, psf_fwhm_arcsec=4.9,
    epoch_mjd=_ymjd(2004.5), epoch_range=(_ymjd(2003), _ymjd(2013)),
    bunit="ct/s", instrument_key="GALEX/FUV",
    irenb_channel="UV2", color_hex="#CC00FF",
)

# ── Master registry ───────────────────────────────────────────────────────────
ALL_SURVEYS: dict[str, Survey] = {
    s.key: s for s in [
        DSS1_RED, DSS1_BLUE,
        DSS2_RED, DSS2_BLUE, DSS2_IR,
        TWOMASS_J, TWOMASS_H, TWOMASS_K,
        WISE_W1, WISE_W2, WISE_W3, WISE_W4,
        PANSTARRS_G, PANSTARRS_R,
        GALEX_NUV, GALEX_FUV,
    ]
}

# ── IrenBLink preset stacks ───────────────────────────────────────────────────

# Standard IrenBLink product definitions as (R, G, B, alpha_source) tuples
IRENB_PRESETS = {
    # RAB+: DSS optical blink product
    # RGB = (DSS2_Red, mean(DSS2_Red, DSS2_Blue), DSS2_Blue) + luminance alpha
    "RAB_PLUS":   [DSS2_RED, DSS2_BLUE],

    # DSS time-domain blink: DSS1 vs DSS2 same band (~40 yr baseline)
    "DSS_BLINK_R": [DSS1_RED, DSS2_RED],
    "DSS_BLINK_B": [DSS1_BLUE, DSS2_BLUE],

    # WISE short: (W2, alpha, W1) — hot dust, stellar photospheres
    "WISE_SHORT":  [WISE_W2, WISE_W1],

    # WISE long: (W4, alpha, W3) — cold dust, PAHs, HII regions
    "WISE_LONG":   [WISE_W4, WISE_W3],

    # 2MASS NIR: (J, H, K) — stellar populations, dust penetration
    "TWOMASS_JHK": [TWOMASS_J, TWOMASS_H, TWOMASS_K],

    # Full IrenBLink stack in wavelength order
    "IRENB_FULL":  [
        DSS1_BLUE, DSS2_BLUE, DSS2_RED, DSS1_RED, DSS2_IR,
        TWOMASS_J, TWOMASS_H, TWOMASS_K,
        WISE_W1, WISE_W2, WISE_W3, WISE_W4,
    ],
}
