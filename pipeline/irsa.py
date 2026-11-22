"""
URANODYNE — IRSA acquisition: SPHEREx DR1 and Euclid DR1.

Acquire-stratum module. Turns a sky position into SPHEREx Level-2 spectral
images (or all-sky-cube cutouts) on disk, reads them with their per-pixel
wavelength, and builds per-exposure feature mosaics (ice optical depth, PAH /
H I line emission) following Hora et al. (2026, arXiv:2603.12390).

Euclid DR1 is served by IRSA from AWS S3 only; thin anonymous-S3 helpers are
provided. Euclid's wide survey avoids the Galactic plane, so it is a context /
extragalactic source for MWVO, not an IrenBLink band.

Confidence
----------
Facts about IRSA services are tagged in ``VERIFICATION`` ("search" = confirmed
from IRSA pages via web search on 2026-11-20; "prior" = carried over from the
SPHEREx Quick Releases, not re-verified for DR1; "unknown"). See
``docs/irsa-dr1-integration.md``. Run the ATOP checklist there and update
``VERIFICATION`` as items are confirmed.

Guardrails
----------
- MWVO does not recalibrate IRSA/SSDC data: L2 values are used as delivered.
- Optical-depth and emission maps are returned flagged ``uncorrected=True``
  (no public banding correction exists).
- Do not mix Quick-Release and DR1 frames in one mosaic.
- fita is imported lazily and only by ``to_fita_layer`` (one-way dependency).

Command line (reads target from config.yaml)::

    python -m uranodyne.pipeline.irsa collections
    python -m uranodyne.pipeline.irsa discover
    python -m uranodyne.pipeline.irsa fetch --max-frames 2
    python -m uranodyne.pipeline.irsa cube
"""

from __future__ import annotations

import argparse
import hashlib
import logging
import time
import urllib.parse
import urllib.request
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

log = logging.getLogger(__name__)

# ── Service facts ────────────────────────────────────────────────────────────

SPHEREX_COLLECTIONS: dict[str, str] = {
    "dr1": "spherex_dr1",            # L2 spectral images, Data Release 1
    "dr1_cube": "spherex_dr1_cube",  # all-sky spectral cube, 102 channels
    "qr3": "spherex_qr3",
    "qr2": "spherex_qr2",            # Hora et al. 2026 input
}
SPHEREX_N_CHANNELS: int = 102
SPHEREX_PIXEL_SCALE_ARCSEC: float = 6.15
DEFAULT_CUTOUT_TEMPLATE: str = "{url}?center={ra:.6f},{dec:.6f}&size={size_deg:.5f}"

EUCLID_DR1_BUCKET: str = "nasa-irsa-euclid-dr1"
EUCLID_DR1_PREFIX: str = "dr1/"
EUCLID_Q1_BUCKET: str = "nasa-irsa-euclid-q1"
EUCLID_MIN_ABS_B_DEG: float = 20.0  # below this, warn: outside Euclid Wide footprint

VERIFICATION: dict[str, str] = {
    "spherex_dr1 collection": "search",
    "spherex_dr1_cube collection": "search",
    "spherex_qr3 collection": "search",
    "spherex_qr2 collection": "prior",
    "cube has 102 channels": "search",
    "cube tiling / pixel scale / spectral encoding": "unknown",
    "L2 EXTNAMEs IMAGE/FLAGS/VARIANCE/ZODI/PSF/WCS-WAVE": "prior",
    "L2 wavelength via WCS key='W' (-TAB)": "prior",
    "L2 flag bit positions": "prior",
    "cutout URL syntax": "prior",
    "euclid bucket nasa-irsa-euclid-dr1 / prefix dr1/": "search",
    "euclid DR1 in SIA/TAP/Data Explorer": "unknown",
}

# ── Flag bits and the two-mask rule ──────────────────────────────────────────

FLAG_BITS: dict[str, int] = {
    "TRANSIENT": 0, "OVERFLOW": 1, "SUR_ERROR": 2, "NONFUNC": 6, "DICHROIC": 7,
    "MISSING_DATA": 9, "HOT": 10, "COLD": 11, "FULLSAMPLE": 12, "PHANMISS": 14,
    "NONLINEAR": 15, "PERSIST": 17, "OUTLIER": 19, "SOURCE": 21,
}


def _bits(names: Iterable[str]) -> int:
    """Combine named flag bits into one integer mask."""
    out = 0
    for n in names:
        out |= 1 << FLAG_BITS[n]
    return out


#: Fit / signal mask — detector-untrustworthy pixels only (keeps source flux).
BAD_BITS: int = _bits(["SUR_ERROR", "NONFUNC", "MISSING_DATA", "HOT", "COLD",
                       "NONLINEAR", "PERSIST"])
#: Background mask — also removes source flux, outliers, overflow, transients.
BAD_BITS_BCG: int = BAD_BITS | _bits(["OVERFLOW", "TRANSIENT", "SOURCE", "OUTLIER"])


def make_masks(flags: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(fit_mask, bkg_mask)``; True means the pixel is excluded.

    SOURCE and OUTLIER appear only in the background mask: real source flux is
    signal for a fit but a contaminant for a background median.
    """
    f = np.asarray(flags).astype(np.uint32)
    return (f & np.uint32(BAD_BITS)) != 0, (f & np.uint32(BAD_BITS_BCG)) != 0


def background_median(image: np.ndarray, bkg_mask: np.ndarray) -> float:
    """Median background with the over-mask fallback.

    In bright extended ISM fields the official masks can remove every pixel;
    then flag masking is dropped (finite pixels only) instead of returning NaN.
    """
    finite = np.isfinite(image)
    good = finite & ~bkg_mask
    if not good.any():
        log.warning("background: flag mask removed every pixel; using finite pixels only")
        good = finite
    if not good.any():
        return float("nan")
    return float(np.median(image[good]))


# ── Spectral features (Hora et al. 2026; edit per target) ────────────────────

@dataclass(frozen=True)
class SpectralFeature:
    """One spectral feature with its flanking continuum anchors (µm)."""

    name: str
    line_um: float
    band_um: tuple[float, float]      # slice range for the line mosaic
    cont_lo_um: float                 # continuum anchor, blue side
    cont_hi_um: float                 # continuum anchor, red side
    kind: str                         # "tau" (absorption) or "emission"
    cont_halfwidth_um: float = 0.05   # slice half-width around each anchor


FEATURES: dict[str, SpectralFeature] = {
    f.name: f for f in [
        SpectralFeature("H2O", 3.05, (2.80, 3.20), 2.70, 3.60, "tau"),
        SpectralFeature("CO2", 4.27, (4.20, 4.34), 4.05, 4.45, "tau"),
        SpectralFeature("CO", 4.67, (4.60, 4.74), 4.50, 4.85, "tau"),
        SpectralFeature("PAH", 3.28, (3.24, 3.34), 2.77, 3.85, "emission"),
        SpectralFeature("BrA", 4.05, (4.03, 4.08), 3.90, 4.20, "emission"),
    ]
}

#: Narrower DR1 line ranges: with >=2 passes the feature can be sampled near the
#: LVF response peak almost everywhere, reducing banding. Use when coverage allows.
FEATURES_DR1_NARROW: dict[str, SpectralFeature] = {
    "H2O": SpectralFeature("H2O", 3.05, (2.98, 3.12), 2.70, 3.60, "tau"),
    "CO2": SpectralFeature("CO2", 4.27, (4.24, 4.30), 4.05, 4.45, "tau"),
    "CO": SpectralFeature("CO", 4.67, (4.64, 4.70), 4.50, 4.85, "tau"),
    "PAH": SpectralFeature("PAH", 3.28, (3.26, 3.31), 2.77, 3.85, "emission"),
    "BrA": FEATURES["BrA"],
}


# ── Config ───────────────────────────────────────────────────────────────────

def load_config(path: Path | None = None) -> dict[str, Any]:
    """Load ``config.yaml`` (repo root by default) as a dict."""
    import yaml

    path = path or Path(__file__).resolve().parent.parent / "config.yaml"
    with Path(path).open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def _irsa_cfg(cfg: Mapping[str, Any]) -> dict[str, Any]:
    """Return the ``irsa.spherex`` block merged over defaults."""
    defaults = {
        "collection": SPHEREX_COLLECTIONS["dr1"],
        "cube_collection": SPHEREX_COLLECTIONS["dr1_cube"],
        "cache_dir": "data/spherex",
        "cutout_template": DEFAULT_CUTOUT_TEMPLATE,
        "max_frames": 50,
        "retries": 4,
    }
    defaults.update((cfg.get("irsa") or {}).get("spherex") or {})
    return defaults


# ── Discovery ────────────────────────────────────────────────────────────────

def list_collections(filter_text: str = "spherex") -> Any:
    """Return IRSA collections whose names contain ``filter_text``."""
    from astroquery.ipac.irsa import Irsa

    return Irsa.list_collections(filter=filter_text)


def discover_spherex(
    ra_deg: float,
    dec_deg: float,
    radius_arcmin: float,
    collection: str = SPHEREX_COLLECTIONS["dr1"],
    wavelength_um: tuple[float, float] | None = None,
) -> Any:
    """Query IRSA SIA2 for SPHEREx images overlapping a circle.

    Parameters
    ----------
    ra_deg, dec_deg : field centre, ICRS degrees.
    radius_arcmin   : search radius.
    collection      : SIA2 collection (``spherex_dr1`` for L2, ``spherex_dr1_cube``).
    wavelength_um   : optional (lo, hi); keeps rows whose ObsCore ``em_min``/``em_max``
                      (metres) overlap it, when those columns are present.

    Returns
    -------
    astropy.table.Table of SIA2/ObsCore rows (``access_url`` per image).
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astroquery.ipac.irsa import Irsa

    coord = SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs")
    table = Irsa.query_sia(pos=(coord, radius_arcmin * u.arcmin), collection=collection)
    log.info("SIA2 %s: %d rows within %.1f' of (%.4f, %.4f)",
             collection, len(table), radius_arcmin, ra_deg, dec_deg)
    if wavelength_um and {"em_min", "em_max"} <= set(table.colnames):
        lo, hi = (w * 1e-6 for w in wavelength_um)
        keep = (np.asarray(table["em_max"]) >= lo) & (np.asarray(table["em_min"]) <= hi)
        table = table[keep]
        log.info("  %d rows overlap %.2f–%.2f µm", len(table), *wavelength_um)
    return table


def spherex_cutout_url(
    access_url: str,
    ra_deg: float,
    dec_deg: float,
    size_arcmin: float,
    template: str = DEFAULT_CUTOUT_TEMPLATE,
) -> str:
    """Build an IRSA on-the-fly cutout URL from an image access URL."""
    base = access_url.split("?", 1)[0]
    return template.format(url=base, ra=ra_deg, dec=dec_deg, size_deg=size_arcmin / 60.0)


# ── Download with cache and retries ──────────────────────────────────────────

def _cache_name(url: str) -> str:
    """Stable, filesystem-safe file name for a URL."""
    stem = Path(urllib.parse.urlparse(url).path).stem or "irsa"
    digest = hashlib.sha1(url.encode("utf-8")).hexdigest()[:12]
    return f"{stem}_{digest}.fits"


def download_cached(url: str, cache_dir: Path, retries: int = 4, timeout: float = 120.0) -> Path:
    """Download ``url`` into ``cache_dir`` once; retry with exponential backoff.

    IRSA SIA/DataLink/cutout calls fail transiently often enough that retries
    are part of the method, not an afterthought.
    """
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    target = cache_dir / _cache_name(url)
    if target.exists() and target.stat().st_size > 0:
        log.debug("cache hit %s", target.name)
        return target
    tmp = target.with_suffix(".part")
    for attempt in range(retries + 1):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp, tmp.open("wb") as fh:
                while chunk := resp.read(1 << 20):
                    fh.write(chunk)
            tmp.replace(target)
            log.info("downloaded %s (%.1f MB)", target.name, target.stat().st_size / 1e6)
            return target
        except Exception as exc:
            if attempt == retries:
                tmp.unlink(missing_ok=True)
                raise
            wait = 2 ** (attempt + 1)
            log.warning("download failed (%s); retry %d/%d in %ds", exc, attempt + 1,
                        retries, wait)
            time.sleep(wait)
    raise RuntimeError("unreachable")


# ── Level-2 reader ───────────────────────────────────────────────────────────

@dataclass
class SpherexL2Frame:
    """One SPHEREx Level-2 exposure (or cutout), zodi-subtracted if available."""

    image: np.ndarray                     # MJy/sr
    flags: np.ndarray                     # uint32
    variance: np.ndarray | None
    zodi: np.ndarray | None
    wcs: Any                              # celestial astropy WCS
    wavelength_um: np.ndarray | None   # per-pixel central wavelength
    header: Any
    path: Path | None = None
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def fit_mask(self) -> np.ndarray:
        """Detector-untrustworthy pixels (True = excluded)."""
        return make_masks(self.flags)[0]

    @property
    def bkg_mask(self) -> np.ndarray:
        """Pixels excluded from background estimates (True = excluded)."""
        return make_masks(self.flags)[1]


def _hdu(hdul: Any, name: str, fallback_index: int | None) -> Any:
    """Return HDU by EXTNAME, else by index, else None."""
    try:
        return hdul[name]
    except KeyError:
        if fallback_index is not None and fallback_index < len(hdul):
            log.warning("EXTNAME %s missing; using HDU[%d]", name, fallback_index)
            return hdul[fallback_index]
        return None


def _to_um(values: np.ndarray, unit: Any) -> np.ndarray:
    """Convert wavelength values in ``unit`` (astropy WCS normalises to SI) to µm."""
    import astropy.units as u

    unit = u.Unit(unit) if str(unit) else u.m
    return (np.asarray(values, dtype=float) * unit).to_value(u.um)


def spherex_wavelength_map(hdul: Any, header: Any, shape: tuple[int, int]) -> np.ndarray | None:
    """Per-pixel central wavelength (µm) from the alternate spectral WCS ``key='W'``.

    Returns None (and warns) if the spectral WCS cannot be evaluated; callers
    must not substitute a guessed wavelength.
    """
    from astropy.wcs import WCS

    try:
        wcs_w = WCS(header, fobj=hdul, key="W")
        ny, nx = shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        world = wcs_w.pixel_to_world_values(xx.ravel(), yy.ravel())
        wav = np.asarray(world[0] if isinstance(world, (tuple, list)) else world, dtype=float)
        return _to_um(wav.reshape(shape), wcs_w.wcs.cunit[0])
    except Exception as exc:  # noqa: BLE001
        log.warning("spectral WCS (key='W') unavailable: %s — wavelength map is None", exc)
        return None


def read_spherex_l2(path: Path, subtract_zodi: bool = True) -> SpherexL2Frame:
    """Read a SPHEREx L2 MEF (or cutout of one).

    ``IMAGE`` minus ``ZODI`` (when present and ``subtract_zodi``) is returned as
    ``image``. Calibration is used as delivered; nothing is rescaled.
    """
    from astropy.io import fits
    from astropy.wcs import WCS

    path = Path(path)
    with fits.open(path, memmap=False) as hdul:
        img_hdu = _hdu(hdul, "IMAGE", 1)
        if img_hdu is None or img_hdu.data is None:
            raise ValueError(f"{path.name}: no IMAGE extension")
        header = img_hdu.header.copy()
        image = np.asarray(img_hdu.data, dtype=float)
        flags_hdu = _hdu(hdul, "FLAGS", 2)
        flags = (np.asarray(flags_hdu.data).astype(np.uint32) if flags_hdu is not None
                 else np.zeros(image.shape, np.uint32))
        var_hdu = _hdu(hdul, "VARIANCE", None)
        variance = np.asarray(var_hdu.data, dtype=float) if var_hdu is not None else None
        zodi_hdu = _hdu(hdul, "ZODI", None)
        zodi = np.asarray(zodi_hdu.data, dtype=float) if zodi_hdu is not None else None
        wavelength = spherex_wavelength_map(hdul, header, image.shape)
        wcs = WCS(header).celestial
    if subtract_zodi and zodi is not None:
        image = image - zodi
    elif subtract_zodi:
        log.warning("%s: no ZODI extension; image not zodi-subtracted", path.name)
    return SpherexL2Frame(image=image, flags=flags, variance=variance, zodi=zodi, wcs=wcs,
                          wavelength_um=wavelength, header=header, path=path,
                          meta={"zodi_subtracted": bool(subtract_zodi and zodi is not None)})


# ── Slicing, reprojection, mosaics ───────────────────────────────────────────

def slice_frame_by_wavelength(frame: SpherexL2Frame, lo_um: float, hi_um: float,
                              use_fit_mask: bool = True) -> np.ndarray:
    """Return a copy of ``frame.image`` with pixels outside [lo, hi] µm set to NaN."""
    if frame.wavelength_um is None:
        raise ValueError("frame has no wavelength map; cannot slice")
    out = np.array(frame.image, dtype=float, copy=True)
    wav = frame.wavelength_um
    keep = np.isfinite(wav) & (wav >= lo_um) & (wav <= hi_um)
    if use_fit_mask:
        keep &= ~frame.fit_mask
    out[~keep] = np.nan
    return out


def reproject_slice(data: np.ndarray, wcs_in: Any, wcs_out: Any,
                    shape_out: tuple[int, int]) -> np.ndarray:
    """Reproject ONE frame onto the target grid (frames carry rotation + shear)."""
    from reproject import reproject_interp

    arr, _ = reproject_interp((data, wcs_in), wcs_out, shape_out=shape_out)
    return arr


def mosaic_sigma_clip(stack: np.ndarray, sigma: float = 3.0) -> tuple[np.ndarray, np.ndarray]:
    """Mean of an (N, ny, nx) stack; sigma-reject where >=3 samples exist.

    Returns ``(mosaic, coverage)`` where ``coverage`` counts finite samples, so
    single-coverage regions can be shown rather than hidden.
    """
    from astropy.stats import sigma_clip

    stack = np.asarray(stack, dtype=float)
    coverage = np.isfinite(stack).sum(axis=0)
    out = np.full(stack.shape[1:], np.nan)
    with np.errstate(invalid="ignore"), _quiet_nanmean():
        plain = np.nanmean(stack, axis=0)
        out[coverage > 0] = plain[coverage > 0]
        rej = coverage >= 3
        if rej.any():
            clipped = sigma_clip(stack, sigma=sigma, axis=0, masked=True)
            cmean = np.nanmean(clipped.filled(np.nan), axis=0)
            out[rej] = cmean[rej]
    return out, coverage


class _quiet_nanmean:
    """Context manager silencing 'Mean of empty slice' warnings."""

    def __enter__(self) -> None:
        import warnings

        self._cm = warnings.catch_warnings()
        self._cm.__enter__()
        warnings.simplefilter("ignore", category=RuntimeWarning)

    def __exit__(self, *exc: object) -> None:
        self._cm.__exit__(*exc)


def build_band_mosaic(frames: Sequence[SpherexL2Frame], lo_um: float, hi_um: float,
                      target_wcs: Any, shape_out: tuple[int, int]
                      ) -> tuple[np.ndarray, np.ndarray]:
    """Slice each frame to [lo, hi] µm, reproject per frame, sigma-clip mosaic."""
    layers = []
    for fr in frames:
        if fr.wavelength_um is None:
            continue
        sl = slice_frame_by_wavelength(fr, lo_um, hi_um)
        if not np.isfinite(sl).any():
            continue
        layers.append(reproject_slice(sl, fr.wcs, target_wcs, shape_out))
    if not layers:
        log.warning("no frame samples %.3f–%.3f µm", lo_um, hi_um)
        nan = np.full(shape_out, np.nan)
        return nan, np.zeros(shape_out, int)
    return mosaic_sigma_clip(np.stack(layers))


def _interp_continuum(cont_lo: np.ndarray, cont_hi: np.ndarray, wl_line: float,
                      wl_lo: float, wl_hi: float) -> np.ndarray:
    """Linear continuum interpolation to the line wavelength."""
    frac = (wl_line - wl_lo) / (wl_hi - wl_lo)
    return cont_lo + frac * (cont_hi - cont_lo)


def optical_depth(line: np.ndarray, cont_lo: np.ndarray, cont_hi: np.ndarray,
                  wl_line: float, wl_lo: float, wl_hi: float) -> np.ndarray:
    """τ = ln(F_cont / F_line). Underestimates τ once τ ≳ 1 (foreground ceiling)."""
    cont = _interp_continuum(cont_lo, cont_hi, wl_line, wl_lo, wl_hi)
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = np.log(cont / line)
    tau[~np.isfinite(tau)] = np.nan
    return tau


def emission_map(line: np.ndarray, cont_lo: np.ndarray, cont_hi: np.ndarray,
                 wl_line: float, wl_lo: float, wl_hi: float) -> np.ndarray:
    """Continuum-subtracted line emission (MJy/sr)."""
    return line - _interp_continuum(cont_lo, cont_hi, wl_line, wl_lo, wl_hi)


def feature_map(frames: Sequence[SpherexL2Frame], feature: SpectralFeature,
                target_wcs: Any, shape_out: tuple[int, int]) -> dict[str, Any]:
    """Build a τ or emission map for ``feature`` from L2 frames.

    Returns a dict with ``map``, ``coverage`` (line-band samples per pixel),
    ``kind``, ``feature`` and ``uncorrected=True`` (no public banding correction).
    """
    hw = feature.cont_halfwidth_um
    line, cov = build_band_mosaic(frames, *feature.band_um, target_wcs, shape_out)
    c_lo, _ = build_band_mosaic(frames, feature.cont_lo_um - hw, feature.cont_lo_um + hw,
                                target_wcs, shape_out)
    c_hi, _ = build_band_mosaic(frames, feature.cont_hi_um - hw, feature.cont_hi_um + hw,
                                target_wcs, shape_out)
    args = (line, c_lo, c_hi, feature.line_um, feature.cont_lo_um, feature.cont_hi_um)
    data = optical_depth(*args) if feature.kind == "tau" else emission_map(*args)
    return {"map": data, "coverage": cov, "kind": feature.kind,
            "feature": feature.name, "uncorrected": True}


def write_feature_fits(result: Mapping[str, Any], target_wcs: Any, path: Path,
                       collection: str = SPHEREX_COLLECTIONS["dr1"]) -> Path:
    """Write a feature map + coverage as a two-HDU FITS file (overwrite=True)."""
    from astropy.io import fits

    hdr = target_wcs.to_header()
    hdr["FEATURE"] = result["feature"]
    hdr["MAPKIND"] = result["kind"]
    hdr["BUNIT"] = "" if result["kind"] == "tau" else "MJy/sr"
    hdr["UNCORR"] = (True, "no banding correction (Hora+2026 sec 2.1.2)")
    hdr["SRCCOLL"] = (collection, "IRSA SIA2 collection")
    hdr["METHOD"] = "Hora+2026 per-exposure; arXiv:2603.12390"
    hdus = fits.HDUList([
        fits.PrimaryHDU(np.asarray(result["map"], np.float32), header=hdr),
        fits.ImageHDU(np.asarray(result["coverage"], np.int16), header=hdr, name="COVERAGE"),
    ])
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    hdus.writeto(path, overwrite=True)
    return path


# ── All-sky cube ─────────────────────────────────────────────────────────────

def read_spherex_cube(path: Path) -> tuple[np.ndarray, np.ndarray, Any]:
    """Read a DR1 cube (or cutout) generically through its FITS WCS.

    Returns ``(cube[n_chan, ny, nx], wavelength_um[n_chan], celestial_wcs)``.
    Raises if no spectral axis is found rather than guessing an encoding.
    """
    from astropy.io import fits
    from astropy.wcs import WCS

    with fits.open(Path(path), memmap=False) as hdul:
        hdu = next((h for h in hdul if h.data is not None and np.ndim(h.data) == 3), None)
        if hdu is None:
            raise ValueError(f"{Path(path).name}: no 3-D HDU")
        w = WCS(hdu.header, fobj=hdul)
        if not w.has_spectral:
            raise ValueError("cube WCS has no spectral axis; check DR1 cube docs")
        cube = np.asarray(hdu.data, dtype=float)
        n = cube.shape[0]
        spec = w.spectral
        wav = np.asarray(spec.pixel_to_world_values(np.arange(n)), dtype=float).ravel()
        return cube, _to_um(wav, spec.wcs.cunit[0]), w.celestial


def cube_channel(cube: np.ndarray, wavelength_um: np.ndarray, target_um: float) -> tuple[np.ndarray, float]:
    """Return the cube plane nearest ``target_um`` and its wavelength."""
    i = int(np.nanargmin(np.abs(np.asarray(wavelength_um) - target_um)))
    return cube[i], float(wavelength_um[i])


# ── Euclid DR1 (anonymous S3) ────────────────────────────────────────────────

def galactic_latitude(ra_deg: float, dec_deg: float) -> float:
    """Galactic latitude (deg) of an ICRS position."""
    from astropy.coordinates import SkyCoord

    return float(SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs").galactic.b.deg)


def euclid_footprint_warning(ra_deg: float, dec_deg: float) -> str | None:
    """Return a warning string when a target is too close to the Galactic plane."""
    b = galactic_latitude(ra_deg, dec_deg)
    if abs(b) < EUCLID_MIN_ABS_B_DEG:
        return (f"|b| = {abs(b):.1f}° < {EUCLID_MIN_ABS_B_DEG:.0f}°: Euclid Wide Survey "
                "avoids the Galactic plane; expect no DR1 coverage here")
    return None


def _s3() -> Any:
    """Anonymous s3fs filesystem."""
    import s3fs

    return s3fs.S3FileSystem(anon=True)


def euclid_ls(subpath: str = "", bucket: str = EUCLID_DR1_BUCKET,
              prefix: str = EUCLID_DR1_PREFIX) -> list[str]:
    """List ``s3://bucket/prefix/subpath`` anonymously."""
    path = f"{bucket}/{prefix}{subpath}".rstrip("/")
    return list(_s3().ls(path))


def euclid_open(key: str, bucket: str = EUCLID_DR1_BUCKET) -> Any:
    """Open a Euclid DR1 FITS object from S3 with astropy (lazy, fsspec)."""
    from astropy.io import fits

    key = key.removeprefix("s3://").removeprefix(f"{bucket}/")
    return fits.open(f"s3://{bucket}/{key}", fsspec_kwargs={"anon": True}, use_fsspec=True)


# ── FITA bridge (lazy, one-way) ──────────────────────────────────────────────

def to_fita_layer(data: np.ndarray, target_wcs: Any, wavelength_um: float, name: str,
                  layer_id: int = 1, bandwidth_um: float | None = None,
                  coverage: np.ndarray | None = None) -> Any:
    """Wrap a 2-D SPHEREx product as a ``fita.layer.FITALayer`` (imports fita lazily).

    Pixels with zero coverage are passed as the FITA mask.
    """
    from fita.layer import FITALayer  # one-way: uranodyne -> fita

    mask = None if coverage is None else (np.asarray(coverage) == 0)
    return FITALayer(
        flux_data=np.asarray(data, np.float32),
        layer_id=layer_id,
        name=name,
        wave_cval=wavelength_um * 1e-6,
        wave_bwid=None if bandwidth_um is None else bandwidth_um * 1e-6,
        wcs=target_wcs,
        extra_header={"INSTRUME": "SPHEREx", "SRCARCH": "IRSA"},
        mask_data=mask,
    )


# ── CLI ──────────────────────────────────────────────────────────────────────

def main(argv: Sequence[str] | None = None) -> int:
    """Command-line entry: collections | discover | fetch | cube."""
    p = argparse.ArgumentParser(prog="python -m uranodyne.pipeline.irsa",
                                description="SPHEREx/Euclid DR1 retrieval from IRSA")
    p.add_argument("action", choices=["collections", "discover", "fetch", "cube"])
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--max-frames", type=int, default=None)
    p.add_argument("--filter", default="spherex", help="collections filter text")
    a = p.parse_args(argv)

    cfg = load_config(a.config)
    logging.basicConfig(level=(cfg.get("logging") or {}).get("level", "INFO"),
                        format="%(levelname)s %(name)s: %(message)s")
    if a.action == "collections":
        print(list_collections(a.filter))
        return 0

    tgt = cfg["target"]
    ra, dec = float(tgt["ra_deg"]), float(tgt["dec_deg"])
    size = float(tgt["field_arcmin"])
    sx = _irsa_cfg(cfg)
    cache = Path(sx["cache_dir"])
    if (w := euclid_footprint_warning(ra, dec)):
        log.info("Euclid: %s", w)

    coll = sx["cube_collection"] if a.action == "cube" else sx["collection"]
    table = discover_spherex(ra, dec, size / 2.0, collection=coll)
    if a.action == "discover":
        cols = [c for c in ("obs_id", "energy_bandpassname", "em_min", "em_max", "t_min",
                            "access_url") if c in table.colnames]
        table[cols].pprint(max_lines=40, max_width=160)
        return 0

    n = a.max_frames or int(sx["max_frames"])
    for row in table[:n]:
        url = spherex_cutout_url(str(row["access_url"]), ra, dec, size, sx["cutout_template"])
        path = download_cached(url, cache, retries=int(sx["retries"]))
        if a.action == "cube":
            cube, wav, _ = read_spherex_cube(path)
            log.info("%s: cube %s, %.3f–%.3f µm", path.name, cube.shape, wav.min(), wav.max())
        else:
            fr = read_spherex_l2(path)
            wr = ("none" if fr.wavelength_um is None else
                  f"{np.nanmin(fr.wavelength_um):.3f}–{np.nanmax(fr.wavelength_um):.3f} µm")
            log.info("%s: %s, λ %s, fit-masked %.1f%%", path.name, fr.image.shape, wr,
                     100 * fr.fit_mask.mean())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
