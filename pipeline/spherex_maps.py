"""
URANODYNE — SPHEREx DR1 feature maps (CO₂ ice τ, PAH 3.28 µm, H₂O ice τ).

Measure-stratum companion to ``pipeline/irsa.py``. Builds Hora et al. (2026)
per-exposure feature maps over a field from SPHEREx DR1 Level-2 frames, streaming
frames from disk (hundreds of frames do not fit in memory):

    discover (D4–D6) → fetch/reuse cutouts → per frame: mask, reproject image and
    per-pixel wavelength onto a Galactic TAN grid → per band: 2-pass σ-clipped
    accumulation (n, Σx, Σx², Σλ) → line/continuum mosaics → τ or emission map.

Every map ships with its **coverage** and its **sampled-wavelength** map, so the
two causes of striping can be told apart (see ``striping_diagnostics``):

- *coverage stripes*: follow frame edges / scan direction, track ``COVERAGE``;
- *banding* (Hora §2.1.2): the feature is sampled at different points of each
  pixel's LVF response, so depth tracks the per-pixel centre wavelength ``LAMBDA``.

Layout on disk (nothing is ever deleted)::

    <survey_root>/<field name>/raw data/       DR1 L2 cutouts (cache, reused)
    <survey_root>/<field name>/process data/   maps, quick-looks, report, frame list

Command line::

    python -m uranodyne.pipeline.irsa map --scale 2 --features CO2,PAH \\
        --survey-root "D:\\SPHEREx survey" --reuse-dir "C:\\Users\\astro\\SPHEREx_ICES"
"""

from __future__ import annotations

import json
import logging
import time
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import irsa

log = logging.getLogger(__name__)

#: Relative noise floor for leave-one-out clipping (fraction of the others' mean).
REL_FLOOR: float = 0.02

#: Leave-one-out clipping needs >= 3 OTHER samples to estimate a spread, i.e. n >= 4.
#: Pixels with n == 3 use the median of their three samples instead.
MIN_CLIP_SAMPLES: int = 4

#: Detectors needed per feature (D4 2.42–3.82, D5 3.81–4.43, D6 4.41–5.01 µm).
#: PAH's red continuum (3.80–3.90 µm) straddles the D4/D5 edge: without D5 about half
#: of that band is empty and the map is striped by coverage gaps (Rho Oph, 2026-11-28).
FEATURE_DETECTORS: dict[str, tuple[str, ...]] = {
    "PAH": ("SPHEREx-D4", "SPHEREx-D5"),
    "H2O": ("SPHEREx-D4",),
    "CO2": ("SPHEREx-D5", "SPHEREx-D6"),
    "CO": ("SPHEREx-D6",),
    "BrA": ("SPHEREx-D5",),
}


# ── Grid ─────────────────────────────────────────────────────────────────────

def target_grid(ra_deg: float, dec_deg: float, size_arcmin: float,
                pixscale_arcsec: float = irsa.SPHEREX_PIXEL_SCALE_ARCSEC,
                frame: str = "galactic") -> tuple[Any, tuple[int, int]]:
    """Square TAN grid centred on the target, Galactic by default (MWVO convention)."""
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS

    n = int(np.ceil(size_arcmin * 60.0 / pixscale_arcsec))
    n += n % 2 == 0  # odd → target on a pixel centre
    c = SkyCoord(ra_deg, dec_deg, unit="deg", frame="icrs")
    w = WCS(naxis=2)
    if frame == "galactic":
        g = c.galactic
        w.wcs.ctype = ["GLON-TAN", "GLAT-TAN"]
        w.wcs.crval = [g.l.deg, g.b.deg]
    else:
        w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
        w.wcs.crval = [ra_deg, dec_deg]
    w.wcs.crpix = [(n + 1) / 2, (n + 1) / 2]
    w.wcs.cdelt = [-pixscale_arcsec / 3600.0, pixscale_arcsec / 3600.0]
    return w, (n, n)


# ── Bands ────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Band:
    """A wavelength slice that becomes one mosaic."""

    name: str
    lo_um: float
    hi_um: float


def feature_bands(feat: irsa.SpectralFeature) -> dict[str, Band]:
    """Line, blue-continuum and red-continuum bands of a feature."""
    hw = feat.cont_halfwidth_um
    return {
        "line": Band(f"{feat.name}_line", *feat.band_um),
        "cont_lo": Band(f"{feat.name}_cont_lo", feat.cont_lo_um - hw, feat.cont_lo_um + hw),
        "cont_hi": Band(f"{feat.name}_cont_hi", feat.cont_hi_um - hw, feat.cont_hi_um + hw),
    }


# ── Fetch with reuse ─────────────────────────────────────────────────────────

def index_local_l2(dirs: Iterable[Path]) -> dict[str, Path]:
    """Index local SPHEREx L2 files by basename stem (``level2_<obs>D<n>_spx_l2b-v..``).

    Only files whose stem exactly matches a discovery row's product name are reused,
    which guarantees the same release and pipeline version (never mixes DR1 and QR).
    """
    found: dict[str, Path] = {}
    dirs = [Path(d) for d in dirs]
    for d in dirs:
        d = Path(d)
        if not d.exists():
            log.warning("reuse dir not found: %s", d)
            continue
        for p in d.rglob("level2_*.fits"):
            found.setdefault(p.stem, p)
    log.info("local index: %d SPHEREx L2 files under %d folder(s)", len(found), len(dirs))
    return found


def _product_stem(access_url: str) -> str:
    """Product file stem from an IRSA access URL."""
    return Path(access_url.split("?", 1)[0]).stem


def _is_full_frame(path: Path) -> bool:
    """True when a local L2 file is a full 2040×2040 detector frame."""
    from astropy.io import fits

    try:
        h = fits.getheader(path, "IMAGE")
        return int(h.get("NAXIS1", 0)) >= 2000 and int(h.get("NAXIS2", 0)) >= 2000
    except Exception:  # noqa: BLE001
        return False


def _nooverlap_marker(cached: Path) -> Path:
    """Small marker file recording that a cutout request does not overlap the field."""
    return cached.with_suffix(".nooverlap")


def fetch_field_frames(table: Any, ra_deg: float, dec_deg: float, size_arcmin: float,
                       raw_dir: Path, local_index: Mapping[str, Path] | None = None,
                       workers: int = 4, retries: int = 4,
                       template: str = irsa.DEFAULT_CUTOUT_TEMPLATE
                       ) -> list[dict[str, Any]]:
    """Return one record per discovery row: ``{stem, path, source}``.

    Reuse order: (1) a local **full frame** with the same product stem (superset of
    any cutout); (2) a cutout already in ``raw_dir`` for the same request (cache);
    (3) download the cutout into ``raw_dir``. Nothing is deleted.
    """
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    local_index = local_index or {}
    recs: list[dict[str, Any]] = []
    todo: list[tuple[int, str]] = []
    for i, row in enumerate(table):
        stem = _product_stem(str(row["access_url"]))
        rec = {"stem": stem, "detector": str(row["energy_bandpassname"]),
               "obs_id": str(row["obs_id"]), "path": None, "source": None}
        lp = local_index.get(stem)
        if lp is not None and _is_full_frame(lp):
            rec.update(path=str(lp), source="reused-full-frame")
        else:
            url = irsa.spherex_cutout_url(str(row["access_url"]), ra_deg, dec_deg,
                                          size_arcmin, template)
            cached = raw_dir / irsa._cache_name(url)
            if cached.exists() and cached.stat().st_size > 0:
                rec.update(path=str(cached), source="reused-cutout")
            elif _nooverlap_marker(cached).exists():
                rec.update(source="no-overlap")          # remembered from an earlier run
            else:
                todo.append((i, url))
        recs.append(rec)

    log.info("frames: %d total, %d reused, %d to download", len(recs),
             len(recs) - len(todo), len(todo))
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futs = {pool.submit(irsa.download_cached, url, raw_dir, retries): i for i, url in todo}
        for k, fut in enumerate(as_completed(futs), 1):
            i = futs[fut]
            try:
                recs[i].update(path=str(fut.result()), source="downloaded")
            except Exception as exc:  # noqa: BLE001
                if getattr(exc, "code", None) == 422:
                    # IRSA: "Arrays do not overlap" — the search circle caught a frame
                    # whose cutout box misses the field. Expected, not an error.
                    recs[i].update(source="no-overlap")
                    url_i = dict(todo)[i]
                    _nooverlap_marker(raw_dir / irsa._cache_name(url_i)).write_text(
                        url_i + "\n", encoding="utf-8")
                else:
                    recs[i].update(source=f"failed: {exc}")
                    log.error("download failed for %s: %s", recs[i]["stem"], exc)
            if k % 25 == 0 or k == len(todo):
                log.info("  downloaded %d/%d (%.0f s)", k, len(todo), time.time() - t0)
    return recs


# ── Streaming accumulation ───────────────────────────────────────────────────

@dataclass
class _Acc:
    """Per-band running sums for the two-pass σ-clipped mean."""

    shape: tuple[int, int]
    n: np.ndarray = field(init=False)
    s: np.ndarray = field(init=False)
    ss: np.ndarray = field(init=False)
    sl: np.ndarray = field(init=False)

    def __post_init__(self) -> None:
        self.n = np.zeros(self.shape, np.int32)
        self.s = np.zeros(self.shape)
        self.ss = np.zeros(self.shape)
        self.sl = np.zeros(self.shape)

    def add(self, x: np.ndarray, lam: np.ndarray, ok: np.ndarray) -> None:
        """Add samples ``x`` (with wavelengths ``lam``) where ``ok``."""
        self.n[ok] += 1
        self.s[ok] += x[ok]
        self.ss[ok] += x[ok] ** 2
        self.sl[ok] += lam[ok]


def _reproject_frame(fr: irsa.SpherexL2Frame, wcs_out: Any, shape: tuple[int, int],
                     mask_artifacts: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """Reproject a frame's masked image and its wavelength map onto the target grid."""
    from reproject import reproject_interp

    img = np.array(fr.image, dtype=float)
    fit_mask, _ = irsa.make_masks(fr.flags, mask_artifacts=mask_artifacts)
    img[fit_mask] = np.nan
    lam = np.array(fr.wavelength_um, dtype=float)
    lam[~np.isfinite(img)] = np.nan
    out_img, _ = reproject_interp((img, fr.wcs), wcs_out, shape_out=shape)
    out_lam, _ = reproject_interp((lam, fr.wcs), wcs_out, shape_out=shape)
    return out_img, out_lam


def coarse_grid(wcs_out: Any, shape: tuple[int, int], k: int) -> tuple[Any, tuple[int, int]]:
    """The same projection as ``wcs_out`` with pixels k× larger (for offset solving)."""
    w = wcs_out.deepcopy()
    w.wcs.cdelt = np.asarray(w.wcs.cdelt) * k
    w.wcs.crpix = (np.asarray(w.wcs.crpix) - 0.5) / k + 0.5
    return w, (int(np.ceil(shape[0] / k)), int(np.ceil(shape[1] / k)))


def solve_offsets(samples: Mapping[str, np.ndarray], n_iter: int = 30,
                  min_overlap: int = 20) -> dict[str, float]:
    """Per-frame additive offsets that make overlapping frames agree.

    ``samples`` maps frame id → coarse-grid slice (NaN off-band). Model
    x_f(p) = sky(p) + o_f. Each iteration sets o_f to the median of
    x_f − sky_others over pixels another frame also covers, where sky_others is the
    leave-one-out mean of the other frames' offset-corrected values (a frame never
    "agrees with itself"). Offsets are re-centred to median 0 each iteration, so the
    mosaic's overall level is kept. Frames with fewer than ``min_overlap`` shared
    pixels get 0.
    """
    ids = list(samples)
    if len(ids) < 2:
        return {i: 0.0 for i in ids}
    x = np.stack([samples[i] for i in ids])            # (F, ny, nx)
    fin = np.isfinite(x)
    n = fin.sum(axis=0)
    o = np.zeros(len(ids))
    for _ in range(n_iter):
        y = np.where(fin, x - o[:, None, None], 0.0)
        tot = y.sum(axis=0)
        new = np.zeros_like(o)
        for f in range(len(ids)):
            ov = fin[f] & (n >= 2)
            if ov.sum() < min_overlap:
                continue
            others = (tot[ov] - y[f][ov]) / (n[ov] - 1)
            new[f] = float(np.median(x[f][ov] - others))
        new -= np.median(new[new != 0]) if np.any(new != 0) else 0.0
        if np.max(np.abs(new - o)) < 1e-6 * (np.nanstd(x[fin]) + 1e-12):
            o = new
            break
        o = new
    return {i: float(v) for i, v in zip(ids, o)}


def accumulate_bands(paths: Sequence[Path], bands: Sequence[Band], wcs_out: Any,
                     shape: tuple[int, int], sigma: float = 3.0,
                     mask_artifacts: bool = True, match_offsets: bool = True,
                     offset_bin: int = 8) -> dict[str, dict[str, Any]]:
    """Streaming σ-clipped mosaics for ``bands``, with optional background matching.

    Pass 0 (``match_offsets``): reproject every frame onto an ``offset_bin``× coarser
    grid and solve one additive offset per frame per band from the overlaps
    (``solve_offsets``); the offsets are subtracted in passes 1 and 2. This removes
    the coverage stripes left by per-frame background differences where few frames
    overlap.

    Pass 1: n, Σx, Σx² per pixel. Pass 2: re-read each frame and, where n ≥ 4, reject
    a sample lying more than ``sigma`` × the leave-one-out σ (floored at ``REL_FLOOR``
    of the others' mean) from the mean of the other samples. Pixels with n = 3 take
    the median of their three samples (Hora's ≥3-sample rejection, without the bias of
    a two-sample spread); pixels with n < 3 keep the plain mean. Returns per band
    ``{mosaic, coverage, kept, lambda}``.
    """
    lo = min(b.lo_um for b in bands)
    hi = max(b.hi_um for b in bands)
    acc1 = {b.name: _Acc(shape) for b in bands}
    acc2 = {b.name: _Acc(shape) for b in bands}
    useful: list[Path] = []
    offsets: dict[str, dict[str, float]] = {b.name: {} for b in bands}

    def frames(pass_paths: Sequence[Path], grid: tuple[Any, tuple[int, int]] | None = None
               ) -> Iterable[tuple[Path, np.ndarray, np.ndarray]]:
        g_wcs, g_shape = grid or (wcs_out, shape)
        for k, p in enumerate(pass_paths, 1):
            try:
                fr = irsa.read_spherex_l2(Path(p))
            except Exception as exc:  # noqa: BLE001
                log.error("unreadable %s: %s", Path(p).name, exc)
                continue
            if fr.wavelength_um is None:
                log.warning("%s: no wavelength map; skipped", Path(p).name)
                continue
            w = fr.wavelength_um
            if not (np.nanmax(w) >= lo and np.nanmin(w) <= hi):
                continue
            img, lam = _reproject_frame(fr, g_wcs, g_shape, mask_artifacts)
            if k % 50 == 0:
                log.info("    frame %d/%d", k, len(pass_paths))
            yield Path(p), img, lam

    if match_offsets:
        cw, cs = coarse_grid(wcs_out, shape, offset_bin)
        log.info("pass 0: background matching on a %dx%d grid over %d frames",
                 cs[1], cs[0], len(paths))
        coarse: dict[str, dict[str, np.ndarray]] = {b.name: {} for b in bands}
        for p, img, lam in frames(paths, (cw, cs)):
            for b in bands:
                ok = np.isfinite(img) & (lam >= b.lo_um) & (lam <= b.hi_um)
                if ok.sum() >= 4:
                    coarse[b.name][str(p)] = np.where(ok, img, np.nan).astype(np.float32)
        for b in bands:
            offsets[b.name] = solve_offsets(coarse[b.name])
            v = np.array(list(offsets[b.name].values()) or [0.0])
            log.info("  %-12s offsets for %d frames: median |o| %.3g, max |o| %.3g MJy/sr",
                     b.name, len(v), np.median(np.abs(v)), np.max(np.abs(v)))
        del coarse

    def corrected(p: Path, img: np.ndarray, b: Band) -> np.ndarray:
        o = offsets[b.name].get(str(p), 0.0)
        return img - o if o else img

    log.info("pass 1/2 over %d frames", len(paths))
    for p, img, lam in frames(paths):
        hit = False
        for b in bands:
            ok = np.isfinite(img) & (lam >= b.lo_um) & (lam <= b.hi_um)
            if ok.any():
                acc1[b.name].add(corrected(p, img, b), lam, ok)
                hit = True
        if hit:
            useful.append(p)

    # Pixels with exactly 3 samples: leave-one-out would judge each sample against only
    # two others, whose spread is meaningless, and rejected the brightest sample in most
    # such pixels (median bias -0.06 MJy/sr on Rho Oph PAH, along the coverage strips).
    # Keep their 3 values and take the median instead (robust to one outlier, unbiased
    # for symmetric noise).
    trip = {b.name: (np.full(shape + (3,), np.nan, np.float32), np.zeros(shape, np.int8))
            for b in bands}

    log.info("pass 2/2 over %d contributing frames", len(useful))
    for p2, img0, lam in frames(useful):
        for b in bands:
            ok = np.isfinite(img0) & (lam >= b.lo_um) & (lam <= b.hi_um)
            if not ok.any():
                continue
            img = corrected(p2, img0, b)
            a1 = acc1[b.name]
            # Leave-one-out clipping: compare each sample with the mean/std of the OTHER
            # samples at that pixel (from the pass-1 sums). Plain mean±σ cannot reject a
            # lone outlier at DR1 depths (max z = (n-1)/sqrt(n) = 1.5 for n = 4).
            three = ok & (a1.n == 3)
            if three.any():
                buf, idx = trip[b.name]
                yy, xx = np.nonzero(three)
                kk = np.minimum(idx[yy, xx], 2)
                buf[yy, xx, kk] = img[yy, xx]
                idx[yy, xx] += 1
            clip = ok & (a1.n >= MIN_CLIP_SAMPLES)
            x = np.where(ok, img, 0.0)
            with np.errstate(invalid="ignore", divide="ignore"):
                m_o = (a1.s - x) / (a1.n - 1)
                v_o = np.maximum((a1.ss - x**2) / (a1.n - 1) - m_o**2, 0.0)
                thr = sigma * np.maximum(np.sqrt(v_o), REL_FLOOR * np.abs(m_o))
                reject = clip & (np.abs(x - m_o) > thr)
            acc2[b.name].add(img, lam, ok & ~reject)

    out: dict[str, dict[str, np.ndarray]] = {}
    for b in bands:
        a1, a2 = acc1[b.name], acc2[b.name]
        with np.errstate(invalid="ignore", divide="ignore"):
            mos = np.where(a2.n > 0, a2.s / a2.n, np.nan)
            lam_c = np.where(a2.n > 0, a2.sl / a2.n, np.nan)
        buf, idx = trip[b.name]
        med3 = (a1.n == 3) & (idx == 3)
        if med3.any():
            mos[med3] = np.median(buf[med3], axis=1)
        out[b.name] = {"mosaic": mos, "coverage": a1.n.copy(), "kept": a2.n.copy(),
                       "lambda": lam_c, "offsets": offsets[b.name]}
        log.info("  %-12s %.3f–%.3f µm: median coverage %.0f, %.1f%% of pixels filled",
                 b.name, b.lo_um, b.hi_um, np.median(a1.n), 100 * np.mean(a1.n > 0))
    return out


# ── Feature maps and striping diagnostics ────────────────────────────────────

def feature_product(feat: irsa.SpectralFeature, mos: Mapping[str, Mapping[str, np.ndarray]]
                    ) -> dict[str, Any]:
    """Combine band mosaics into a τ (absorption) or emission map (uncorrected)."""
    b = feature_bands(feat)
    line = mos[b["line"].name]["mosaic"]
    c_lo = mos[b["cont_lo"].name]["mosaic"]
    c_hi = mos[b["cont_hi"].name]["mosaic"]
    args = (line, c_lo, c_hi, feat.line_um, feat.cont_lo_um, feat.cont_hi_um)
    data = irsa.optical_depth(*args) if feat.kind == "tau" else irsa.emission_map(*args)
    return {"map": data, "kind": feat.kind, "feature": feat.name, "uncorrected": True}


def _highpass(a: np.ndarray, size: int = 31) -> np.ndarray:
    """Remove large-scale structure with a NaN-aware median filter."""
    from scipy.ndimage import median_filter

    filled = np.where(np.isfinite(a), a, np.nanmedian(a))
    small = median_filter(filled, size=size, mode="nearest")
    out = a - small
    out[~np.isfinite(a)] = np.nan
    return out


def _corr(x: np.ndarray, y: np.ndarray) -> float:
    """Pearson correlation over pixels where both are finite."""
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 100 or np.std(x[ok]) == 0 or np.std(y[ok]) == 0:
        return float("nan")
    return float(np.corrcoef(x[ok], y[ok])[0, 1])


def _binned(a: np.ndarray, k: int) -> np.ndarray:
    """NaN-median k×k block binning (k = 1 returns the input as float)."""
    a = np.asarray(a, float)
    if k <= 1:
        return a
    n0, n1 = (a.shape[0] // k) * k, (a.shape[1] // k) * k
    b = a[:n0, :n1].reshape(n0 // k, k, n1 // k, k)
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmedian(b, axis=(1, 3))


def striping_diagnostics(feat: irsa.SpectralFeature, product: Mapping[str, Any],
                         mos: Mapping[str, Mapping[str, np.ndarray]]) -> dict[str, Any]:
    """Attribute stripes in a feature map to coverage or to LVF banding, at two scales.

    The map, the line band's coverage and |λ_sampled − λ_feature| are high-passed and
    correlated. Banding predicts the map tracks the wavelength offset; coverage
    striping (too few overlapping frames to average out per-frame offsets) predicts it
    tracks coverage. Large maps are 8×8-binned and measured at ~4′ and ~17′ over the
    faintest 70 % of pixels (bright nebulosity would dominate otherwise); small maps
    are measured at full resolution.
    """
    b = feature_bands(feat)
    line = mos[b["line"].name]
    cov = line["coverage"]
    filled = cov > 0
    big = min(cov.shape) >= 800
    k, scales = (8, (5, 21)) if big else (1, (31,))
    m = _binned(product["map"], k)
    c = _binned(cov.astype(float), k)
    dl = _binned(np.abs(line["lambda"] - feat.line_um), k)
    mask = np.isfinite(m)
    if big:
        mask &= m < np.nanpercentile(m, 70)
    corr_cov, corr_lam = [], []
    for sc in scales:
        hm = _highpass(m, sc)
        corr_cov.append(_corr(np.where(mask, hm, np.nan), _highpass(c, sc)))
        corr_lam.append(_corr(np.where(mask, hm, np.nan), _highpass(dl, sc)))
    pix = k * irsa.SPHEREX_PIXEL_SCALE_ARCSEC / 60.0
    res = {
        "feature": feat.name,
        "line_band_um": list(feat.band_um),
        "pixels_filled_pct": round(100 * float(np.mean(filled)), 1),
        "coverage_median": float(np.median(cov[filled])) if filled.any() else 0.0,
        "coverage_p05_p95": [int(np.percentile(cov[filled], 5)),
                             int(np.percentile(cov[filled], 95))] if filled.any() else [0, 0],
        "lambda_sampled_offset_um_median": float(np.nanmedian(np.abs(line["lambda"]
                                                                     - feat.line_um))),
        "scales_arcmin": [round(sc * pix, 1) for sc in scales],
        "corr_map_vs_coverage": [round(v, 3) for v in corr_cov],
        "corr_map_vs_lambda_offset": [round(v, 3) for v in corr_lam],
        "single_sample_pct": round(100 * float(np.mean(cov[filled] < 3)), 1)
        if filled.any() else 100.0,
    }
    cc = float(np.nanmax(np.abs(corr_cov))) if np.isfinite(corr_cov).any() else np.nan
    cl = float(np.nanmax(np.abs(corr_lam))) if np.isfinite(corr_lam).any() else np.nan
    if np.isnan(cc) and np.isnan(cl):
        verdict = "undetermined (too few pixels)"
    elif cl > max(0.2, 1.5 * cc):
        verdict = "banding (LVF sampling): stripes follow the sampled wavelength"
    elif cc > max(0.2, 1.5 * cl):
        verdict = ("coverage: stripes follow the number of overlapping frames "
                   "(per-frame offsets not averaged out)")
    elif max(cc, cl) < 0.1:
        verdict = "no significant stripe signal"
    else:
        verdict = "mixed: both coverage and LVF sampling contribute"
    res["verdict"] = verdict
    return res


def diagnose_fits(path: Path, feat: irsa.SpectralFeature) -> dict[str, Any]:
    """Re-run ``striping_diagnostics`` on a written feature MEF (no frames needed)."""
    from astropy.io import fits

    b = feature_bands(feat)
    with fits.open(Path(path)) as h:
        prod = {"map": h[0].data.astype(float)}
        mos = {b[key].name: {"mosaic": h[key.upper()].data.astype(float),
                             "coverage": h[f"{key.upper()}_COV"].data.astype(int),
                             "lambda": h[f"{key.upper()}_LAM"].data.astype(float)}
               for key in ("line", "cont_lo", "cont_hi")}
    return striping_diagnostics(feat, prod, mos)


# ── Output ───────────────────────────────────────────────────────────────────

def write_products(out_dir: Path, wcs_out: Any, feat: irsa.SpectralFeature,
                   product: Mapping[str, Any], mos: Mapping[str, Mapping[str, np.ndarray]],
                   meta: Mapping[str, Any]) -> Path:
    """Write one MEF per feature: MAP + per-band MOSAIC/COVERAGE/LAMBDA (overwrite=True)."""
    from astropy.io import fits

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    hdr = wcs_out.to_header()
    hdr["FEATURE"] = feat.name
    hdr["MAPKIND"] = feat.kind
    hdr["BUNIT"] = "" if feat.kind == "tau" else "MJy/sr"
    hdr["UNCORR"] = (True, "no banding correction (Hora+2026 sec 2.1.2)")
    hdr["SRCCOLL"] = (meta.get("collection", "spherex_dr1"), "IRSA SIA2 collection")
    hdr["NFRAMES"] = (int(meta.get("n_frames", 0)), "frames read")
    hdr["METHOD"] = "Hora+2026 per-exposure; arXiv:2603.12390"
    hdr["BKGMATCH"] = (bool(meta.get("match_offsets", True)), "per-frame offsets matched")
    hdr["LINEUM"] = (feat.line_um, "[um] feature centre")
    hdus = [fits.PrimaryHDU(np.asarray(product["map"], np.float32), header=hdr)]
    for key, band in feature_bands(feat).items():
        m = mos[band.name]
        bh = wcs_out.to_header()
        bh["BANDLO"], bh["BANDHI"] = band.lo_um, band.hi_um
        tag = key.upper()
        hdus += [fits.ImageHDU(np.asarray(m["mosaic"], np.float32), bh, name=f"{tag}"),
                 fits.ImageHDU(m["coverage"].astype(np.int16), bh, name=f"{tag}_COV"),
                 fits.ImageHDU(np.asarray(m["lambda"], np.float32), bh, name=f"{tag}_LAM")]
    sfx = "_bkgmatched" if meta.get("match_offsets", True) else ""
    path = out_dir / f"{meta['field_slug']}_{feat.name}_{feat.kind}_uncorrected{sfx}.fits"
    fits.HDUList(hdus).writeto(path, overwrite=True)
    return path


def quicklook_png(path_png: Path, feat: irsa.SpectralFeature, product: Mapping[str, Any],
                  mos: Mapping[str, Mapping[str, np.ndarray]], wcs_out: Any,
                  title: str) -> Path:
    """Four-panel PNG: feature map, line coverage, sampled wavelength, line mosaic."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    line = mos[feature_bands(feat)["line"].name]
    panels = [
        (product["map"], "τ (uncorrected)" if feat.kind == "tau" else "emission MJy/sr",
         "magma" if feat.kind == "emission" else "viridis"),
        (line["coverage"].astype(float), "line-band coverage (samples)", "cividis"),
        (line["lambda"], "sampled λ in line band (µm)", "coolwarm"),
        (line["mosaic"], "line-band mosaic MJy/sr", "gray"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12, 11), subplot_kw={"projection": wcs_out})
    for ax, (data, label, cmap) in zip(axes.ravel(), panels):
        d = np.asarray(data, float)
        fin = d[np.isfinite(d)]
        vmin, vmax = (np.percentile(fin, [1, 99]) if fin.size else (0, 1))
        im = ax.imshow(d, origin="lower", cmap=cmap, vmin=vmin, vmax=vmax)
        ax.set_title(label, fontsize=10)
        ax.coords[0].set_axislabel("l")
        ax.coords[1].set_axislabel("b")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.suptitle(title, fontsize=12)
    fig.tight_layout()
    path_png = Path(path_png)
    fig.savefig(path_png, dpi=110)
    plt.close(fig)
    return path_png


# ── Orchestration ────────────────────────────────────────────────────────────

def run_map(cfg: Mapping[str, Any], features: Sequence[str], scale: float,
            survey_root: Path, field_name: str | None = None,
            reuse_dirs: Sequence[Path] = (), workers: int = 4,
            max_frames: int | None = None, narrow: bool | None = None,
            match_offsets: bool = True) -> dict[str, Any]:
    """Discover, fetch/reuse, accumulate and write feature maps for the config target."""
    tgt = cfg["target"]
    ra, dec = float(tgt["ra_deg"]), float(tgt["dec_deg"])
    size = float(tgt["field_arcmin"]) * float(scale)
    field_name = field_name or str(tgt.get("name", "field"))
    sx = irsa._irsa_cfg(cfg)
    narrow = sx.get("narrow_ranges", True) if narrow is None else narrow
    table_src = irsa.FEATURES_DR1_NARROW if narrow else irsa.FEATURES
    feats = [table_src[f] for f in features]

    base = Path(survey_root) / field_name
    raw_dir, out_dir = base / "raw data", base / "process data"
    out_dir.mkdir(parents=True, exist_ok=True)
    log.info("field %s: %.0f′ × %.0f′ (scale %.1f) → %s", field_name, size, size, scale, base)

    dets = sorted({d for f in features for d in FEATURE_DETECTORS[f]})
    table = irsa.discover_spherex(ra, dec, size / 2.0 * np.sqrt(2.0),
                                  collection=sx["collection"])
    table = table[np.isin(np.asarray(table["energy_bandpassname"]).astype(str), dets)]
    if max_frames:
        table = table[:max_frames]
    log.info("%d frames on %s", len(table), ", ".join(dets))

    index = index_local_l2(list(reuse_dirs)) if reuse_dirs else {}
    recs = fetch_field_frames(table, ra, dec, size * 1.05, raw_dir, index, workers,
                              int(sx["retries"]), sx["cutout_template"])
    tag = "_".join(sorted(features))
    (out_dir / f"frames_{tag}.json").write_text(json.dumps(recs, indent=1), encoding="utf-8")
    good = [r for r in recs if r["path"]]

    wcs_out, shape = target_grid(ra, dec, size)
    report: dict[str, Any] = {"field": field_name, "ra_deg": ra, "dec_deg": dec,
                              "size_arcmin": size, "grid_px": list(shape),
                              "collection": sx["collection"], "narrow_ranges": narrow,
                              "n_frames": len(good), "features": {}}
    slug = field_name.replace(" ", "_")
    for feat in feats:
        fpaths = [Path(r["path"]) for r in good
                  if r["detector"] in FEATURE_DETECTORS[feat.name]]
        log.info("== %s: %d frames", feat.name, len(fpaths))
        bands = list(feature_bands(feat).values())
        mos = accumulate_bands(fpaths, bands, wcs_out, shape, match_offsets=match_offsets)
        offs = {bn: m.get("offsets", {}) for bn, m in mos.items()}
        (out_dir / f"offsets_{feat.name}.json").write_text(  # empty when not matched
            json.dumps({bn: {Path(k).name: v for k, v in d.items()} for bn, d in offs.items()},
                       indent=1), encoding="utf-8")
        prod = feature_product(feat, mos)
        diag = striping_diagnostics(feat, prod, mos)
        meta = {"collection": sx["collection"], "n_frames": len(fpaths), "field_slug": slug,
                "match_offsets": match_offsets}
        fpath = write_products(out_dir, wcs_out, feat, prod, mos, meta)
        sfx = "_bkgmatched" if match_offsets else ""
        png = quicklook_png(out_dir / f"{slug}_{feat.name}_quicklook{sfx}.png", feat, prod, mos,
                            wcs_out, f"{field_name} — SPHEREx DR1 {feat.name} "
                            f"({size:.0f}′, {len(fpaths)} frames, uncorrected"
                            f"{', background-matched' if match_offsets else ''})")
        report["features"][feat.name + sfx] = {"fits": str(fpath), "png": str(png),
                                         "background_matched": match_offsets,
                                         "n_frames": len(fpaths), **diag}
        log.info("   %s → %s | striping: %s", feat.name, fpath.name, diag["verdict"])
    # Merge with earlier runs so a single-feature re-run never drops other features.
    rpath = out_dir / "report.json"
    if rpath.exists():
        try:
            old = json.loads(rpath.read_text(encoding="utf-8"))
            report["features"] = {**old.get("features", {}), **report["features"]}
        except (OSError, ValueError) as exc:
            log.warning("could not merge previous report.json: %s", exc)
    rpath.write_text(json.dumps(report, indent=1), encoding="utf-8")
    return report
