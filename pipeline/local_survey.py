"""
uranodyne.pipeline.local_survey — a SkyView-Jar-like cutout engine over LOCAL originals.

skyview.py fetches 2-D cutouts from NASA SkyView (a network service, PACI class
SCOUTED).  This module serves the same role for the wide-angle ISM tracers that the
MWVO hub already holds at full resolution on disk — Planck 857/353 + polarization,
IRIS, ROSAT diffuse R1/R2, and the Dobashi and 2MASS-derived A_V extinction maps —
returning FITALayers reprojected onto a common frame and PACI-tagged:

    local full-res original present   -> MEASURED
    only a SkyView position-cutout    -> SCOUTED   (promotable to ANCHORED)

Files are located through the census SQLite index (the FITS header digest built by
the census engine) with a filename/glob fallback, so nothing is hard-wired to one
drive layout.  Coordinates are Galactic (glon, glat) to match hi4pi.py.

Requires: astropy.  HEALPix originals (Planck) need healpy; reprojection needs
reproject; SkyView fallback needs astroquery.
"""

from __future__ import annotations
import os
import glob
import sqlite3
import warnings
from pathlib import Path
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple, Union

import numpy as np

from fita.layer import FITALayer
from fita.cube  import FITACube
from . import paci

# ── census locator config ──────────────────────────────────────────────────────
_CENSUS_ENV = "FITA_CENSUS_DB"
_CENSUS_CANDIDATES = [
    r"H:\MWVO_DATA\MWVO_MERGED.db",      # ATOP merged catalog (census U archive U canonical)
    r"C:\Users\astro\MWVO_ARCHIVE.db",
    r"C:\Users\astro\MWVO\census.sqlite",
    r"C:\Users\astro\census.sqlite",
    r"C:\Users\astro\fita\census.sqlite",
]
_LOCAL_ROOT_ENV = "FITA_SURVEY_ROOTS"   # os.pathsep list of extra dirs to glob


@dataclass
class LocalSurvey:
    key:          str
    description:  str
    citation:     str
    fmt:          str                 # 'HEALPIX'|'FITS2D'|'PLATES'|'SKYVIEW'
    kind:         str                 # 'dust'|'polar'|'xray'|'extinction'
    wave_cval_m:  Optional[float] = None
    bunit:        str = ""
    name_tokens:  Tuple[str, ...] = ()          # substrings to match in census/glob
    skyview_name: Optional[str] = None          # SkyView fallback query
    unc_hint:     Union[float, str, None] = None
    color_hex:    str = "#ffffff"
    nested:       bool = False                   # HEALPix ordering if fmt=HEALPIX


# ── registry ────────────────────────────────────────────────────────────────
PLANCK_857 = LocalSurvey(
    "PLANCK_857", "Planck HFI 857 GHz (cold thermal dust, R3.00)",
    "Planck Collaboration 2018 (PR3), HFI_SkyMap_857_2048_R3.00",
    "HEALPIX", "dust", wave_cval_m=350e-6, bunit="MJy/sr",
    name_tokens=("857", "HFI"), skyview_name=None, unc_hint="MAP",
    color_hex="#ffcc66")
PLANCK_353 = LocalSurvey(
    "PLANCK_353", "Planck HFI 353 GHz Stokes I (dust + CMB)",
    "Planck Collaboration 2018 (PR3), HFI_SkyMap_353_2048_R3.00",
    "HEALPIX", "dust", wave_cval_m=850e-6, bunit="K_CMB",
    name_tokens=("353", "HFI"), unc_hint="MAP", color_hex="#ff9966")
PLANCK_353_POL = LocalSurvey(
    "PLANCK_353_POL", "Planck HFI 353 GHz polarization (Q,U -> P, psi)",
    "Planck Collaboration 2018 (PR3), 353 GHz Q/U Stokes maps",
    "HEALPIX", "polar", wave_cval_m=850e-6, bunit="K_CMB",
    name_tokens=("353", "Q", "U"), unc_hint="MAP", color_hex="#cc66ff")
IRIS_100 = LocalSurvey(
    "IRIS_100", "IRIS 100 um (IRAS reprocessed, Miville-Deschenes 2005)",
    "Miville-Deschenes & Lagache 2005, IRIS 100um",
    "FITS2D", "dust", wave_cval_m=100e-6, bunit="MJy/sr",
    name_tokens=("IRIS", "100"), skyview_name="IRIS 100", color_hex="#ff6644")
ROSAT_R1 = LocalSurvey(
    "ROSAT_R1", "ROSAT PSPC R1 band (0.11-0.284 keV diffuse)",
    "Snowden et al. 1997, RASS diffuse R1",
    "FITS2D", "xray", wave_cval_m=6.2e-9, bunit="1e-6 ct/s/arcmin2",
    name_tokens=("RASS", "R1", "ROSAT"), skyview_name="RASS Background 1",
    unc_hint="MAP", color_hex="#66ccff")
ROSAT_R2 = LocalSurvey(
    "ROSAT_R2", "ROSAT PSPC R2 band (0.14-0.284 keV diffuse)",
    "Snowden et al. 1997, RASS diffuse R2",
    "FITS2D", "xray", wave_cval_m=5.6e-9, bunit="1e-6 ct/s/arcmin2",
    name_tokens=("RASS", "R2", "ROSAT"), skyview_name="RASS Background 2",
    unc_hint="MAP", color_hex="#3399ff")
DOBASHI_AV = LocalSurvey(
    "DOBASHI_AV", "Dobashi 2011 dark-cloud A_V atlas (2MASS star counts)",
    "Dobashi 2011, PASJ 63, S1 (AV atlas)",
    "FITS2D", "extinction", wave_cval_m=None, bunit="mag",
    name_tokens=("Dobashi", "AV", "atlas"), unc_hint="MAP", color_hex="#88aa88")
TWOMASS_AV = LocalSurvey(
    "TWOMASS_AV", "2MASS-derived A_V (NICER/NICEST reddening)",
    "Lombardi & Alves 2001 (NICER) / Juvela & Montillaud 2016",
    "FITS2D", "extinction", wave_cval_m=None, bunit="mag",
    name_tokens=("2MASS", "NICER", "extinction", "AV"),
    unc_hint="MAP", color_hex="#aaccaa")

ALL_LOCAL: Dict[str, LocalSurvey] = {s.key: s for s in [
    PLANCK_857, PLANCK_353, PLANCK_353_POL, IRIS_100,
    ROSAT_R1, ROSAT_R2, DOBASHI_AV, TWOMASS_AV]}


# ── locating originals via the census index ─────────────────────────────────
def _census_db() -> Optional[str]:
    env = os.environ.get(_CENSUS_ENV)
    for c in ([env] if env else []) + _CENSUS_CANDIDATES:
        if c and os.path.exists(c):
            return c
    return None


def _census_table(con):
    """Discover a (table, path_col, name_col) with file paths, across schemas.

    Works with the census 'files' table and ATOP's MWVO_MERGED.db 'census_files' /
    'all_files' view — so the locator is not tied to one catalog layout.
    """
    tables = [r[0] for r in con.execute(
        "SELECT name FROM sqlite_master WHERE type IN ('table','view')")]
    prefer = ["files", "census_files", "all_files", "archive_files"]
    ordered = [t for t in prefer if t in tables] + [t for t in tables if t not in prefer]
    for t in ordered:
        cols = [r[1] for r in con.execute(f"PRAGMA table_info({t})")]
        pathcol = next((c for c in ("full_path", "path", "filepath") if c in cols), None)
        if not pathcol:
            continue
        namecol = next((c for c in ("filename", "name", "file") if c in cols), pathcol)
        return t, pathcol, namecol
    return None, None, None


def locate(survey: Union[str, LocalSurvey], limit: int = 8) -> List[str]:
    """Return candidate on-disk paths for a survey's original, best-effort.

    Strategy: query the census SQLite (matching filename against the survey's
    name_tokens), then fall back to globbing FITA_SURVEY_ROOTS.  Empty list means
    no local original was found (caller should drop to the SkyView SCOUTED path).
    """
    sv = ALL_LOCAL[survey.upper()] if isinstance(survey, str) else survey
    hits: List[str] = []
    db = _census_db()
    if db and sv.name_tokens:
        try:
            con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
            tbl, pathcol, namecol = _census_table(con)   # schema-agnostic discovery
            if tbl:
                clause = " AND ".join([f"{namecol} LIKE ?"] * len(sv.name_tokens))
                q = f"SELECT {pathcol} FROM {tbl} WHERE {clause} LIMIT ?"
                args = [f"%{t}%" for t in sv.name_tokens] + [limit]
                hits = [r[0] for r in con.execute(q, args)]
            con.close()
        except Exception as e:
            warnings.warn(f"census lookup failed ({e}); falling back to glob")
    if not hits:
        roots = os.environ.get(_LOCAL_ROOT_ENV, "")
        for root in [r for r in roots.split(os.pathsep) if r]:
            for t in sv.name_tokens[:1]:
                hits += glob.glob(os.path.join(root, "**", f"*{t}*.fits"),
                                  recursive=True)
    return list(dict.fromkeys(hits))[:limit]


# ── target frame + extractors ───────────────────────────────────────────────
def galactic_tan_wcs(glon: float, glat: float, size_deg: float, pixels: int = 512):
    """Build a square Galactic TAN WCS centred on (glon, glat)."""
    from astropy.wcs import WCS
    scale = size_deg / pixels
    w = WCS(naxis=2)
    w.wcs.crpix = [(pixels + 1) / 2.0, (pixels + 1) / 2.0]
    w.wcs.crval = [glon, glat]
    w.wcs.cdelt = [-scale, scale]
    w.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
    w.wcs.set()
    return w, (pixels, pixels)


def _healpix_patch(hpx_map: np.ndarray, glon: float, glat: float,
                   size_deg: float, pixels: int, nested: bool):
    """Sample a full-sky HEALPix (Galactic) map onto a TAN patch -> (array, wcs)."""
    import healpy as hp
    w, (ny, nx) = galactic_tan_wcs(glon, glat, size_deg, pixels)
    yy, xx = np.mgrid[0:ny, 0:nx]
    lon, lat = w.wcs_pix2world(xx, yy, 0)
    theta = np.radians(90.0 - lat)
    phi = np.radians(lon % 360.0)
    nside = hp.npix2nside(hpx_map.size)
    pix = hp.ang2pix(nside, theta, phi, nest=nested)
    return hpx_map[pix].astype(np.float32), w


def _read_healpix(path: str) -> Tuple[np.ndarray, bool]:
    import healpy as hp
    m = hp.read_map(path, verbose=False)
    # nest flag is stored in header; read_map returns RING by default.
    return np.asarray(m), False


def _fits2d_cutout(path: str, glon: float, glat: float, size_deg: float):
    """Cutout2D from a projected full-sky 2-D FITS -> (array, wcs)."""
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    with fits.open(path, memmap=True) as h:
        hdu = h[0] if h[0].data is not None else h[1]
        data = np.asarray(hdu.data, dtype=np.float32)
        w = WCS(hdu.header).celestial
    frame = "galactic" if w.wcs.ctype[0].startswith("GLON") else "icrs"
    if frame == "galactic":
        c = SkyCoord(l=glon * u.deg, b=glat * u.deg, frame="galactic")
    else:
        c = SkyCoord(l=glon * u.deg, b=glat * u.deg, frame="galactic").icrs
    cut = Cutout2D(data, c, size_deg * u.deg, wcs=w, mode="partial")
    return cut.data.astype(np.float32), cut.wcs


# ── main entry: one survey -> one FITALayer ─────────────────────────────────
def cutout(
    survey: Union[str, LocalSurvey],
    glon: float, glat: float, size_deg: float,
    pixels: int = 512,
    target_wcs=None, target_shape=None,
    prefer_local: bool = True,
    verbose: bool = True,
) -> Optional[FITALayer]:
    """Extract one wide-angle survey cutout as a PACI-tagged FITALayer.

    Uses the local full-res original (MEASURED) when the census/glob finds one;
    otherwise drops to a SkyView position-cutout (SCOUTED).  If target_wcs is
    given the result is reprojected onto it for pixel-alignment with other layers.
    """
    sv = ALL_LOCAL[survey.upper()] if isinstance(survey, str) else survey
    data = wcs = None
    anchor = paci.SCOUTED

    if prefer_local:
        for path in locate(sv):
            try:
                if sv.fmt == "HEALPIX":
                    m, nest = _read_healpix(path)
                    data, wcs = _healpix_patch(m, glon, glat, size_deg, pixels,
                                               sv.nested or nest)
                else:
                    data, wcs = _fits2d_cutout(path, glon, glat, size_deg)
                anchor = paci.MEASURED
                if verbose:
                    print(f"  [local:{anchor}] {sv.key} <- {os.path.basename(path)}")
                break
            except Exception as e:
                warnings.warn(f"{sv.key}: failed reading {path}: {e}")

    if data is None and sv.skyview_name:                    # SCOUTED fallback
        lyr = _skyview_fallback(sv, glon, glat, size_deg, pixels, verbose)
        if lyr is not None:
            if target_wcs is not None:
                from .reproject import reproject_layer
                lyr = reproject_layer(lyr, target_wcs, target_shape or lyr.shape)
            return lyr

    if data is None:
        warnings.warn(f"{sv.key}: no local original and no SkyView fallback")
        return None

    layer = FITALayer.from_array(data, name=sv.key, wave_cval=sv.wave_cval_m,
                                 stretch_mode="asinh", wcs=wcs)
    layer.extra_header["BUNIT"] = sv.bunit
    layer.extra_header["KIND"] = sv.kind
    layer.extra_header["COLORHEX"] = sv.color_hex
    paci.tag_layer(layer, paci.Provenance(sv.citation, sv.unc_hint, anchor,
                                          "MAP" if sv.unc_hint == "MAP" else "UNKNOWN"))
    if target_wcs is not None:
        from .reproject import reproject_layer
        layer = reproject_layer(layer, target_wcs, target_shape or (pixels, pixels))
    return layer


def _skyview_fallback(sv, glon, glat, size_deg, pixels, verbose):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from .skyview import fetch_survey
    from .surveys import Survey
    icrs = SkyCoord(l=glon * u.deg, b=glat * u.deg, frame="galactic").icrs
    proxy = Survey(key=sv.key, skyview_name=sv.skyview_name, description=sv.description,
                   wave_cval_m=sv.wave_cval_m or 1.0, wave_bwid_m=0.0,
                   pixel_scale_arcsec=size_deg * 3600 / pixels, psf_fwhm_arcsec=0.0,
                   epoch_mjd=51544.5, epoch_range=(51544.5, 51544.5),
                   bunit=sv.bunit, instrument_key="NONE", irenb_channel="X",
                   color_hex=sv.color_hex)
    lyr = fetch_survey(icrs.ra.deg, icrs.dec.deg, size_deg * 30, proxy,
                       pixels=pixels, calibrate=False, verbose=verbose)
    if lyr is not None:
        paci.tag_layer(lyr, paci.Provenance(sv.citation + " [SkyView cutout]",
                                            sv.unc_hint, paci.SCOUTED, "UNKNOWN"))
        lyr.extra_header["KIND"] = sv.kind
    return lyr


# ── polarization + estimator-input presets ──────────────────────────────────
def polarization_layers(q_path: str, u_path: str, glon: float, glat: float,
                        size_deg: float, pixels: int = 512,
                        nested: bool = False) -> FITACube:
    """Decompose Planck 353 GHz Stokes Q/U HEALPix maps into P and psi FITALayers.

    P   = sqrt(Q^2 + U^2)            polarized intensity
    psi = 0.5 * atan2(U, Q)          polarization angle (IAU/HEALPix convention)
    """
    mq, _ = _read_healpix(q_path)
    mu, _ = _read_healpix(u_path)
    q, w = _healpix_patch(mq, glon, glat, size_deg, pixels, nested)
    u, _ = _healpix_patch(mu, glon, glat, size_deg, pixels, nested)
    p = np.hypot(q, u)
    psi = 0.5 * np.arctan2(u, q)
    cube = FITACube(bunit="K_CMB", meta={"SOURCE": "PLANCK_353_POL"})
    lp = FITALayer.from_array(p, name="PLANCK_353_P", wave_cval=850e-6,
                              stretch_mode="asinh", wcs=w)
    lpsi = FITALayer.from_array(psi.astype(np.float32), name="PLANCK_353_PSI",
                                wave_cval=850e-6, stretch_mode="linear", wcs=w)
    cit = PLANCK_353_POL.citation
    paci.tag_layer(lp, paci.Provenance(cit, "MAP", paci.MEASURED, "MAP"))
    paci.tag_layer(lpsi, paci.Provenance(cit, "MAP", paci.MEASURED, "MAP"))
    cube.add_layer(lp); cube.add_layer(lpsi)
    return cube


def absorption_inputs(glon: float, glat: float, size_deg: float,
                      pixels: int = 512, verbose: bool = True) -> Dict[str, FITALayer]:
    """Co-registered input layers for the X-ray absorption estimator.

    Returns {'dobashi_av','twomass_av','rosat_r1','rosat_r2'} all reprojected onto
    one common Galactic TAN grid, each carrying its PACI Anchor Class.  This is the
    hand-off contract consumed by uranodyne.pipeline.xray_absorption.
    """
    target_wcs, target_shape = galactic_tan_wcs(glon, glat, size_deg, pixels)
    keys = {"dobashi_av": "DOBASHI_AV", "twomass_av": "TWOMASS_AV",
            "rosat_r1": "ROSAT_R1", "rosat_r2": "ROSAT_R2"}
    out: Dict[str, FITALayer] = {}
    for slot, key in keys.items():
        out[slot] = cutout(key, glon, glat, size_deg, pixels=pixels,
                           target_wcs=target_wcs, target_shape=target_shape,
                           verbose=verbose)
    out["_wcs"] = target_wcs
    return out


# ── CO molecular tracers (fold-in) ──────────────────────────────────────────
DAME_CO = LocalSurvey(
    "DAME_CO", "Dame 2001 composite CO l-b-v cube (Galactic CAR)",
    "Dame, Hartmann & Thaddeus 2001, ApJ 547, 792 (COGAL_all_mom)",
    "CUBE", "molecular", wave_cval_m=2.6e-3, bunit="K km/s",
    name_tokens=("COGAL_all_mom",), color_hex="#66ff99")
DAME_TAURUS = LocalSurvey(
    "DAME_TAURUS", "Dame DHT21 Taurus 12CO cube (Galactic CAR)",
    "Dame et al. 2001 DHT21 (Taurus)",
    "CUBE", "molecular", wave_cval_m=2.6e-3, bunit="K km/s",
    name_tokens=("DHT21_Taurus",), color_hex="#66ffcc")
OPH_12CO = LocalSurvey(
    "OPH_12CO", "Rho Oph COMPLETE 12CO cube (Galactic CAR; ATOP-reprojected)",
    "Ridge et al. 2006 COMPLETE, OphA_12co_galCAR",
    "CUBE", "molecular", wave_cval_m=2.6e-3, bunit="K km/s",
    name_tokens=("OphA_12co_galCAR",), color_hex="#33ddaa")
OPH_13CO = LocalSurvey(
    "OPH_13CO", "Rho Oph COMPLETE 13CO cube (Galactic CAR; ATOP-reprojected)",
    "Ridge et al. 2006 COMPLETE, OphA_13co_galCAR",
    "CUBE", "molecular", wave_cval_m=2.7e-3, bunit="K km/s",
    name_tokens=("OphA_13co_galCAR",), color_hex="#22bb99")
CO_SURVEYS = {s.key: s for s in [DAME_CO, DAME_TAURUS, OPH_12CO, OPH_13CO]}
ALL_LOCAL.update(CO_SURVEYS)


def co_wco(survey, glon: float, glat: float, size_deg: float,
           vmin_kms: Optional[float] = None, vmax_kms: Optional[float] = None,
           target_wcs=None, target_shape=None, verbose: bool = True) -> Optional[FITALayer]:
    """Velocity-integrated CO W_CO [K km/s] as a PACI-tagged FITALayer.

    Reuses the HI4PI cube engine (Dame products share the VELO/GLON/GLAT-CAR layout).
    For equatorial-SIN cubes (Rho Oph COMPLETE) the Galactic centre is converted to
    RA/Dec so the native WCS resolves it — then reprojected onto target_wcs (make the
    common Galactic grid the reprojection target, never the other way).
    """
    from . import hi4pi
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sv = ALL_LOCAL[survey.upper()] if isinstance(survey, str) else survey
    paths = locate(sv)
    if not paths:
        warnings.warn(f"{sv.key}: no local cube found"); return None
    cube = hi4pi.HI4PICube(paths[0])
    ctype1 = cube.wcs.wcs.ctype[0]
    if ctype1.startswith("RA"):                          # equatorial-SIN cube
        icrs = SkyCoord(l=glon * u.deg, b=glat * u.deg, frame="galactic").icrs
        lon, lat = icrs.ra.deg, icrs.dec.deg
    else:
        lon, lat = glon, glat
    try:
        sc = cube.subcube(lon, lat, size_deg, vmin_kms, vmax_kms)
    finally:
        cube.close()
    m0, wcs2d, sigma = hi4pi.moment0(sc)
    layer = FITALayer.from_array(m0, name=f"{sv.key}_wco", wave_cval=sv.wave_cval_m,
                                 stretch_mode="asinh", wcs=wcs2d)
    layer.extra_header["BUNIT"] = "K km/s"; layer.extra_header["KIND"] = "molecular"
    paci.tag_layer(layer, paci.Provenance(sv.citation, sigma, paci.MEASURED, "ABS"))
    if target_wcs is not None:
        from .reproject import reproject_layer
        layer = reproject_layer(layer, target_wcs, target_shape or layer.shape)
    return layer
