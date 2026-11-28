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
Facts about IRSA services are tagged in ``VERIFICATION``. All service facts were
checked live against IRSA on 2026-11-28 (Rho Oph field); only the end-to-end
run in ATOP's conda env remains. See ``docs/irsa-dr1-integration.md``.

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
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

log = logging.getLogger(__name__)

# ── Service facts ────────────────────────────────────────────────────────────

#: SIA2 collections as listed by ``Irsa.list_collections(filter='spherex')`` on
#: 2026-11-28. ``spherex_qr2`` is no longer listed (QR2 superseded).
SPHEREX_COLLECTIONS: dict[str, str] = {
    "dr1": "spherex_dr1",              # L2 spectral images, Data Release 1
    "dr1_deep": "spherex_dr1_deep",    # deep-field L2 (ecliptic poles)
    "dr1_cal": "spherex_dr1_cal",      # calibration products
    "dr1_cube": "spherex_dr1_cube",    # all-sky cube, HiPS order-5 tiles, 102 channels
    "qr3": "spherex_qr3",
    "qr3_deep": "spherex_qr3_deep",
}
SPHEREX_N_CHANNELS: int = 102
SPHEREX_PIXEL_SCALE_ARCSEC: float = 6.15
SPHEREX_CUBE_PIXEL_SCALE_ARCSEC: float = 12.88   # HiPS order 5, 512x512 px tiles
DEFAULT_CUTOUT_TEMPLATE: str = "{url}?center={ra:.6f},{dec:.6f}&size={size_deg:.5f}"

EUCLID_DR1_BUCKET: str = "nasa-irsa-euclid-dr1"
EUCLID_DR1_PREFIX: str = "dr1/"
EUCLID_Q1_BUCKET: str = "nasa-irsa-euclid-q1"
EUCLID_DR1_COLLECTIONS: dict[str, str] = {
    "wide_mer_mosaic": "euclid_dr1_wide_DpdMerBksMosaic",
    "deep_mer_mosaic": "euclid_dr1_deep_DpdMerBksMosaic",
    "nir_stacked": "euclid_dr1_DpdNirStackedFrame",
    "vis_stacked": "euclid_dr1_DpdVisStackedFrame",
}
EUCLID_MIN_ABS_B_DEG: float = 20.0  # below this, warn: outside Euclid Wide footprint

#: "live" = checked against IRSA from a cloud session on 2026-11-28 (Rho Oph);
#: "search" = IRSA pages via web search 2026-11-20; "unknown" = not yet checked.
VERIFICATION: dict[str, str] = {
    "spherex_dr1 / _dr1_cube / _dr1_deep / _dr1_cal / _qr3 collections": "live",
    "spherex_qr2 not listed by IRSA SIA2": "live",
    "cube: HiPS order-5 HPX tiles, 512x512, 12.88 arcsec, WAVE-TAB, 102 ch": "live",
    "cube: no celestial cutouts (HTTP 422); read planes remotely via fsspec": "live",
    "L2 EXTNAMEs IMAGE/FLAGS/VARIANCE/ZODI/EPSF/WCS-WAVE (EPSF, not PSF)": "live",
    "L2 wavelength + bandwidth via WCS key='W' (-TAB); SIP must be disabled": "live",
    "L2 flag bits 0-19,21 as QR; DR1 adds 20,22-28 (MSKNnnnn/MSKDnnnn keys)": "live",
    "L2 cutout URL syntax ?center=ra,dec&size=deg": "live",
    "euclid bucket nasa-irsa-euclid-dr1 / prefix dr1/ (anonymous S3 ls)": "live",
    "euclid DR1 in SIA2 (euclid_dr1_* collections)": "live",
    "ATOP end-to-end (Win11, conda env uranodyne, Py 3.11; tests, discover, "
    "fetch, cube)": "live 2026-11-28",
}

# ── Flag bits and the two-mask rule ──────────────────────────────────────────

#: DR1 L2 flag bits, as declared by MSKNnnnn keywords in the FLAGS header
#: (checked 2026-11-28). Bits 20 and 22-28 are new artifact flags in DR1.
FLAG_BITS: dict[str, int] = {
    "TRANSIENT": 0, "OVERFLOW": 1, "SUR_ERROR": 2, "NONFUNC": 6, "DICHROIC": 7,
    "MISSING_DATA": 9, "HOT": 10, "COLD": 11, "FULLSAMPLE": 12, "PHANMISS": 14,
    "NONLINEAR": 15, "PERSIST": 17, "OUTLIER": 19, "CROSSTALK": 20, "SOURCE": 21,
    "GHOST": 22, "GHOST_FPA": 23, "GHOST_EXT": 24, "STREAK": 25, "BLOOM": 26,
    "SNOWBALL": 27, "HALO": 28,
}


def flag_bits_from_header(header: Any) -> dict[str, int]:
    """Read ``MSKNnnnn`` flag-name keywords from a FLAGS header as {name: bit}.

    Logs a warning for every name whose bit differs from ``FLAG_BITS`` or that
    ``FLAG_BITS`` does not know, so a reprocessing that moves bits is noticed.
    """
    bits: dict[str, int] = {}
    for key in header:
        if key.startswith("MSKN") and key[4:].isdigit():
            bits[str(header[key]).strip()] = int(key[4:])
    for name, bit in bits.items():
        if FLAG_BITS.get(name) != bit:
            log.warning("flag %s is bit %d in file but %s in FLAG_BITS", name, bit,
                        FLAG_BITS.get(name))
    return bits


def _bits(names: Iterable[str]) -> int:
    """Combine named flag bits into one integer mask."""
    out = 0
    for n in names:
        out |= 1 << FLAG_BITS[n]
    return out


#: Fit / signal mask — detector-untrustworthy pixels only (keeps source flux).
BAD_BITS: int = _bits(["SUR_ERROR", "NONFUNC", "MISSING_DATA", "HOT", "COLD",
                       "NONLINEAR", "PERSIST"])
#: DR1 artifact flags: spurious light (ghosts, halos, streaks...), never sky signal.
ARTIFACT_BITS: int = _bits(["CROSSTALK", "GHOST", "GHOST_FPA", "GHOST_EXT", "STREAK",
                            "BLOOM", "SNOWBALL", "HALO"])
#: Background mask — also removes source flux, outliers, overflow, transients, artifacts.
BAD_BITS_BCG: int = (BAD_BITS | ARTIFACT_BITS
                     | _bits(["OVERFLOW", "TRANSIENT", "SOURCE", "OUTLIER"]))


def make_masks(flags: np.ndarray, mask_artifacts: bool = True
               ) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(fit_mask, bkg_mask)``; True means the pixel is excluded.

    SOURCE and OUTLIER appear only in the background mask: real source flux is
    signal for a fit but a contaminant for a background median. DR1 artifact
    bits (ghost, halo, streak, ...) add false light, so for diffuse ISM mapping
    they are excluded from the fit mask too unless ``mask_artifacts=False``.
    """
    f = np.asarray(flags).astype(np.uint32)
    fit_bits = BAD_BITS | (ARTIFACT_BITS if mask_artifacts else 0)
    return (f & np.uint32(fit_bits)) != 0, (f & np.uint32(BAD_BITS_BCG)) != 0


def background_median(image: np.ndarray, bkg_mask: np.ndarray,
                      flags: np.ndarray | None = None) -> float:
    """Median background with a tiered over-mask fallback.

    In bright extended ISM fields the official masks can remove every pixel —
    in DR1 cutouts of Rho Oph, SOURCE alone is set on 100% of pixels. Fallback
    order: (1) full background mask; (2) if ``flags`` given, drop only
    SOURCE/OUTLIER but keep detector and artifact bits; (3) finite pixels only.
    """
    finite = np.isfinite(image)
    good = finite & ~bkg_mask
    if not good.any() and flags is not None:
        relaxed = BAD_BITS | ARTIFACT_BITS | _bits(["OVERFLOW", "TRANSIENT"])
        good = finite & ((np.asarray(flags).astype(np.uint32) & np.uint32(relaxed)) == 0)
        if good.any():
            log.info("background: SOURCE/OUTLIER covered every pixel; relaxed to "
                     "detector + artifact bits")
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
            permanent = (isinstance(exc, urllib.error.HTTPError)
                         and 400 <= exc.code < 500 and exc.code != 429)
            if permanent or attempt == retries:
                tmp.unlink(missing_ok=True)
                if permanent:
                    body = exc.read()[:200].decode("utf-8", "replace")
                    log.error("HTTP %d for %s: %s", exc.code, url, body)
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
    bandwidth_um: np.ndarray | None = None  # per-pixel bandwidth (DR1 -TAB axis 2)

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


def spherex_spectral_maps(hdul: Any, header: Any, shape: tuple[int, int]
                          ) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Per-pixel central wavelength and bandwidth (µm) from the spectral WCS ``key='W'``.

    DR1 L2 headers carry SIP sky-distortion keywords that astropy would also
    apply to the alternate WCS; the wavelength table is indexed by detector
    pixel, so SIP is disabled before evaluation (it shifts λ by ~0.007 µm,
    ~20% of a channel, if left on). Returns ``(None, None)`` and warns if the
    spectral WCS cannot be evaluated — callers must not guess a wavelength.
    """
    import warnings

    from astropy.wcs import WCS

    try:
        astropy_log = logging.getLogger("astropy")
        level = astropy_log.level
        astropy_log.setLevel(logging.WARNING)   # SIP notice is logged at INFO
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                wcs_w = WCS(header, fobj=hdul, key="W")
        finally:
            astropy_log.setLevel(level)
        wcs_w.sip = None
        ny, nx = shape
        yy, xx = np.mgrid[0:ny, 0:nx]
        world = wcs_w.pixel_to_world_values(xx.ravel(), yy.ravel())
        axes = list(world) if isinstance(world, (tuple, list)) else [world]
        wav = _to_um(np.asarray(axes[0]).reshape(shape), wcs_w.wcs.cunit[0])
        bw = None
        if len(axes) > 1 and "band" in str(wcs_w.wcs.cname[1]).lower():
            bw = _to_um(np.asarray(axes[1]).reshape(shape), wcs_w.wcs.cunit[1])
        return wav, bw
    except Exception as exc:  # noqa: BLE001
        log.warning("spectral WCS (key='W') unavailable: %s — wavelength map is None", exc)
        return None, None


def spherex_wavelength_map(hdul: Any, header: Any, shape: tuple[int, int]) -> np.ndarray | None:
    """Per-pixel central wavelength (µm); see ``spherex_spectral_maps``."""
    return spherex_spectral_maps(hdul, header, shape)[0]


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
        file_bits = flag_bits_from_header(flags_hdu.header) if flags_hdu is not None else {}
        var_hdu = _hdu(hdul, "VARIANCE", None)
        variance = np.asarray(var_hdu.data, dtype=float) if var_hdu is not None else None
        zodi_hdu = _hdu(hdul, "ZODI", None)
        zodi = np.asarray(zodi_hdu.data, dtype=float) if zodi_hdu is not None else None
        wavelength, bandwidth = spherex_spectral_maps(hdul, header, image.shape)
        wcs = WCS(header).celestial
    if subtract_zodi and zodi is not None:
        image = image - zodi
    elif subtract_zodi:
        log.warning("%s: no ZODI extension; image not zodi-subtracted", path.name)
    return SpherexL2Frame(image=image, flags=flags, variance=variance, zodi=zodi, wcs=wcs,
                          wavelength_um=wavelength, header=header, path=path,
                          meta={"zodi_subtracted": bool(subtract_zodi and zodi is not None),
                                "flag_bits": file_bits},
                          bandwidth_um=bandwidth)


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
    for name in ("line", "cont_lo", "cont_hi", "line_wavelength_um"):
        if name in result:
            hdus.append(fits.ImageHDU(np.asarray(result[name], np.float32), header=hdr,
                                      name=name.upper()[:8]))
    for name in ("coverage_cont_lo", "coverage_cont_hi"):
        if name in result:
            hdus.append(fits.ImageHDU(np.asarray(result[name], np.int16), header=hdr,
                                      name=("COV_" + name.split("_", 2)[2]).upper()))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    hdus.writeto(path, overwrite=True)
    return path


# ── Streaming multi-feature maps (one pass over the frames) ─────────────────

def galactic_target_wcs(ra_deg: float, dec_deg: float, size_arcmin: float,
                        pixel_arcsec: float = SPHEREX_PIXEL_SCALE_ARCSEC
                        ) -> tuple[Any, tuple[int, int]]:
    """Square Galactic (l, b) TAN grid centred on an ICRS position (MWVO ISM frame)."""
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS

    g = SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs").galactic
    n = int(np.ceil(size_arcmin * 60.0 / pixel_arcsec))
    w = WCS(naxis=2)
    w.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
    w.wcs.crval = [g.l.deg, g.b.deg]
    w.wcs.crpix = [(n + 1) / 2.0, (n + 1) / 2.0]
    w.wcs.cdelt = [-pixel_arcsec / 3600.0, pixel_arcsec / 3600.0]
    return w, (n, n)


def feature_bands(features: Iterable[SpectralFeature]) -> dict[str, tuple[float, float]]:
    """Every wavelength band the features need, keyed ``<feature>:line|cont_lo|cont_hi``."""
    bands: dict[str, tuple[float, float]] = {}
    for f in features:
        hw = f.cont_halfwidth_um
        bands[f"{f.name}:line"] = f.band_um
        bands[f"{f.name}:cont_lo"] = (f.cont_lo_um - hw, f.cont_lo_um + hw)
        bands[f"{f.name}:cont_hi"] = (f.cont_hi_um - hw, f.cont_hi_um + hw)
    return bands


def rows_for_bands(table: Any, bands: Mapping[str, tuple[float, float]]) -> Any:
    """Keep SIA2 rows whose detector range (em_min..em_max, metres) overlaps any band."""
    if not {"em_min", "em_max"} <= set(table.colnames):
        return table
    lo = np.asarray(table["em_min"]) * 1e6
    hi = np.asarray(table["em_max"]) * 1e6
    keep = np.zeros(len(table), bool)
    for b_lo, b_hi in bands.values():
        keep |= (hi >= b_lo) & (lo <= b_hi)
    return table[keep]


def build_feature_maps(
    paths_or_frames: Iterable[Path | SpherexL2Frame],
    features: Sequence[SpectralFeature],
    target_wcs: Any,
    shape_out: tuple[int, int],
    delete_files: bool = False,
) -> dict[str, dict[str, Any]]:
    """Build several feature maps in ONE pass: each frame is read, sliced into every
    needed band, reprojected per band, then (optionally) deleted.

    For each feature's line band the per-pixel centre wavelength of the contributing
    samples is mosaicked too (``line_wavelength_um``), for banding assessment.
    Returns ``{feature_name: result}``; each result has ``map``, ``coverage`` (line),
    ``coverage_cont_lo``/``_hi``, the three band mosaics, ``kind`` and
    ``uncorrected=True``.
    """
    bands = feature_bands(features)
    layers: dict[str, list[np.ndarray]] = {k: [] for k in bands}
    wl_layers: dict[str, list[np.ndarray]] = {k: [] for k in bands if k.endswith(":line")}
    n_frames = 0
    for item in paths_or_frames:
        fr = item if isinstance(item, SpherexL2Frame) else read_spherex_l2(Path(item))
        n_frames += 1
        if fr.wavelength_um is not None:
            for key, (lo, hi) in bands.items():
                sl = slice_frame_by_wavelength(fr, lo, hi)
                if not np.isfinite(sl).any():
                    continue
                layers[key].append(reproject_slice(sl, fr.wcs, target_wcs, shape_out)
                                   .astype(np.float32))
                if key in wl_layers:
                    wl = np.where(np.isfinite(sl), fr.wavelength_um, np.nan)
                    wl_layers[key].append(reproject_slice(wl, fr.wcs, target_wcs, shape_out)
                                          .astype(np.float32))
        if delete_files and not isinstance(item, SpherexL2Frame):
            Path(item).unlink(missing_ok=True)
        if n_frames % 25 == 0:
            log.info("processed %d frames; samples per band: %s", n_frames,
                     {k: len(v) for k, v in layers.items()})

    def mosaic(key: str) -> tuple[np.ndarray, np.ndarray]:
        if not layers[key]:
            log.warning("band %s %.3f–%.3f µm: no samples", key, *bands[key])
            return np.full(shape_out, np.nan), np.zeros(shape_out, int)
        return mosaic_sigma_clip(np.stack(layers[key]))

    out: dict[str, dict[str, Any]] = {}
    for f in features:
        line, cov = mosaic(f"{f.name}:line")
        c_lo, cov_lo = mosaic(f"{f.name}:cont_lo")
        c_hi, cov_hi = mosaic(f"{f.name}:cont_hi")
        wl_stack = wl_layers[f"{f.name}:line"]
        with np.errstate(invalid="ignore"), _quiet_nanmean():
            wl_mean = (np.nanmean(np.stack(wl_stack), axis=0) if wl_stack
                       else np.full(shape_out, np.nan))
        args = (line, c_lo, c_hi, f.line_um, f.cont_lo_um, f.cont_hi_um)
        data = optical_depth(*args) if f.kind == "tau" else emission_map(*args)
        out[f.name] = {"map": data, "coverage": cov, "coverage_cont_lo": cov_lo,
                       "coverage_cont_hi": cov_hi, "line": line, "cont_lo": c_lo,
                       "cont_hi": c_hi, "line_wavelength_um": wl_mean, "kind": f.kind,
                       "feature": f.name, "uncorrected": True, "n_frames": n_frames}
    return out


def write_feature_png(result: Mapping[str, Any], target_wcs: Any, path: Path,
                      title: str = "") -> Path:
    """Quick-look PNG: feature map (robust stretch) beside its line-band coverage."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    data = np.asarray(result["map"], float)
    finite = data[np.isfinite(data)]
    lo, hi = (np.percentile(finite, [2, 98]) if finite.size else (0.0, 1.0))
    cmap = "magma" if result["kind"] == "emission" else "viridis"
    fig = plt.figure(figsize=(12, 5.4))
    ax1 = fig.add_subplot(1, 2, 1, projection=target_wcs)
    im = ax1.imshow(data, origin="lower", vmin=lo, vmax=hi, cmap=cmap)
    fig.colorbar(im, ax=ax1, label="τ (uncorrected)" if result["kind"] == "tau"
                 else "MJy/sr (continuum-subtracted, uncorrected)")
    ax1.set_xlabel("Galactic l")
    ax1.set_ylabel("Galactic b")
    ax1.set_title(title or result["feature"])
    ax2 = fig.add_subplot(1, 2, 2, projection=target_wcs)
    cov = np.minimum(np.minimum(result["coverage"], result.get("coverage_cont_lo",
                                                               result["coverage"])),
                     result.get("coverage_cont_hi", result["coverage"]))
    im2 = ax2.imshow(cov, origin="lower", cmap="gray")
    fig.colorbar(im2, ax=ax2, label="samples (min over line / continua)")
    ax2.set_xlabel("Galactic l")
    ax2.set_ylabel(" ")
    ax2.set_title("coverage")
    fig.tight_layout()
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


# ── All-sky cube ─────────────────────────────────────────────────────────────

def _cube_hdu(hdul: Any) -> Any:
    """The cube's data HDU: EXTNAME IMAGE if present, else the first 3-D image."""
    try:
        return hdul["IMAGE"]
    except KeyError:
        pass
    hdu = next((h for h in hdul if h.is_image and h.header.get("NAXIS") == 3), None)
    if hdu is None:
        raise ValueError("no 3-D image HDU in cube file")
    return hdu


def _cube_wcs(hdu: Any, hdul: Any) -> tuple[Any, np.ndarray]:
    """Return ``(full_wcs, wavelength_um)`` for a cube HDU; refuse to guess."""
    from astropy.wcs import WCS

    w = WCS(hdu.header, fobj=hdul)
    if not w.has_spectral:
        raise ValueError("cube WCS has no spectral axis; check DR1 cube docs")
    n = int(hdu.header["NAXIS3"])
    spec = w.spectral
    wav = np.asarray(spec.pixel_to_world_values(np.arange(n)), dtype=float).ravel()
    return w, _to_um(wav, spec.wcs.cunit[0])


def read_spherex_cube(path: Path) -> tuple[np.ndarray, np.ndarray, Any]:
    """Read a local DR1 cube tile through its FITS WCS (HPX celestial + WAVE-TAB).

    Returns ``(cube[n_chan, ny, nx], wavelength_um[n_chan], celestial_wcs)``.
    DR1 tiles are ~320 MB; prefer ``cube_planes_remote`` for a few channels.
    """
    from astropy.io import fits

    with fits.open(Path(path), memmap=False) as hdul:
        hdu = _cube_hdu(hdul)
        w, wav = _cube_wcs(hdu, hdul)
        return np.asarray(hdu.data, dtype=float), wav, w.celestial


def cube_planes_remote(url: str, wavelengths_um: Sequence[float]
                       ) -> tuple[np.ndarray, np.ndarray, Any, dict[str, Any]]:
    """Read only the cube planes nearest ``wavelengths_um`` via HTTP byte ranges.

    DR1 cube tiles use the HEALPix (HPX) projection, which IRSA's cutout service
    does not support (HTTP 422), and are ~320 MB each. fsspec + ``.section``
    fetches just the header, the WCS-WAVE table and the requested planes.

    Returns ``(planes[k, ny, nx], plane_wavelengths_um[k], celestial_wcs, info)``
    where ``info`` holds ``BLANKCH`` (all-NaN channels), ``ORDER`` and ``NPIX``.
    """
    from astropy.io import fits

    with fits.open(url, use_fsspec=True, lazy_load_hdus=True) as hdul:
        hdu = _cube_hdu(hdul)
        w, wav = _cube_wcs(hdu, hdul)
        idx = [int(np.nanargmin(np.abs(wav - t))) for t in wavelengths_um]
        planes = np.stack([np.asarray(hdu.section[i, :, :], dtype=float) for i in idx])
        info = {"BLANKCH": hdul[0].header.get("BLANKCH", ""),
                "ORDER": hdu.header.get("ORDER"), "NPIX": hdu.header.get("NPIX")}
        return planes, wav[idx], w.celestial, info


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
    """Command-line entry: collections | discover | fetch | cube | map."""
    p = argparse.ArgumentParser(prog="python -m uranodyne.pipeline.irsa",
                                description="SPHEREx/Euclid DR1 retrieval from IRSA")
    p.add_argument("action", choices=["collections", "discover", "fetch", "cube", "map"])
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--max-frames", type=int, default=None)
    p.add_argument("--filter", default="spherex", help="collections filter text")
    p.add_argument("--features", default=None,
                   help="map: comma list, e.g. CO2,PAH (default: config irsa.spherex.features)")
    p.add_argument("--keep-files", action="store_true",
                   help="map: keep downloaded cutouts (default: delete after use)")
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
        cols = [c for c in ("obs_id", "energy_bandpassname", "em_min", "em_max")
                if c in table.colnames]
        table[cols].pprint(max_lines=40, max_width=100)   # fits an 80-120 col console
        return 0

    n = a.max_frames or int(sx["max_frames"])
    if a.action == "cube":
        # HPX tiles: no cutout service; read a few feature planes remotely instead.
        targets = [FEATURES[k].line_um for k in ("H2O", "PAH", "CO2")]
        for row in table[:n]:
            planes, wav, cw, info = cube_planes_remote(str(row["access_url"]), targets)
            x, y = cw.world_to_pixel_values(ra, dec)
            inside = 0 <= x < planes.shape[2] and 0 <= y < planes.shape[1]
            log.info("tile NPIX %s: planes %s at %s µm; target %s tile (x=%.0f, y=%.0f); "
                     "blank channels %s", info["NPIX"], planes.shape,
                     np.round(wav, 3).tolist(), "inside" if inside else "outside", x, y,
                     info["BLANKCH"] or "none")
        return 0
    if a.action == "map":
        return _run_map(a, cfg, sx, table, ra, dec, size, cache)
    for row in table[:n]:
        url = spherex_cutout_url(str(row["access_url"]), ra, dec, size, sx["cutout_template"])
        path = download_cached(url, cache, retries=int(sx["retries"]))
        fr = read_spherex_l2(path)
        wr = ("none" if fr.wavelength_um is None else
              f"{np.nanmin(fr.wavelength_um):.3f}–{np.nanmax(fr.wavelength_um):.3f} µm")
        log.info("%s: %s, λ %s, fit-masked %.1f%%", path.name, fr.image.shape, wr,
                 100 * fr.fit_mask.mean())
    return 0


def _run_map(a: argparse.Namespace, cfg: Mapping[str, Any], sx: Mapping[str, Any],
             table: Any, ra: float, dec: float, size: float, cache: Path) -> int:
    """CLI ``map``: stream every needed frame once and write FITS + PNG per feature."""
    feat_table = FEATURES_DR1_NARROW if sx.get("narrow_ranges", True) else FEATURES
    names = (a.features.split(",") if a.features
             else list(sx.get("features", ["H2O", "CO2", "CO", "PAH"])))
    feats = [feat_table[n.strip()] for n in names]
    rows = rows_for_bands(table, feature_bands(feats))
    if a.max_frames:
        rows = rows[: a.max_frames]
    log.info("map %s: %d of %d frames have a detector covering the needed bands",
             [f.name for f in feats], len(rows), len(table))
    target_wcs, shape = galactic_target_wcs(ra, dec, size)

    def paths() -> Iterable[Path]:
        for i, row in enumerate(rows, 1):
            url = spherex_cutout_url(str(row["access_url"]), ra, dec, size,
                                     sx["cutout_template"])
            try:
                yield download_cached(url, cache, retries=int(sx["retries"]))
            except Exception as exc:  # noqa: BLE001 - skip one bad frame, keep the map
                log.warning("frame %d/%d skipped: %s", i, len(rows), exc)

    results = build_feature_maps(paths(), feats, target_wcs, shape,
                                 delete_files=not a.keep_files)
    out_dir = Path((cfg.get("paths") or {}).get("output_dir", "output")) / "spherex"
    stem = str(cfg["target"].get("name", "target")).replace(" ", "_")
    for name, res in results.items():
        fits_path = write_feature_fits(res, target_wcs,
                                       out_dir / f"{stem}_{name}_{res['kind']}_dr1.fits",
                                       collection=sx["collection"])
        png = write_feature_png(res, target_wcs, fits_path.with_suffix(".png"),
                                title=f"{cfg['target'].get('name', '')} {name} "
                                      f"({res['kind']}, uncorrected) — SPHEREx DR1")
        cov = np.minimum(np.minimum(res["coverage"], res["coverage_cont_lo"]),
                         res["coverage_cont_hi"])
        finite = np.isfinite(res["map"])
        log.info("%s: %s, %s; covered %.0f%% of field, median samples %.0f; map median %.4g",
                 name, fits_path, png.name, 100 * finite.mean(),
                 np.median(cov[cov > 0]) if (cov > 0).any() else 0,
                 np.nanmedian(res["map"]) if finite.any() else float("nan"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
