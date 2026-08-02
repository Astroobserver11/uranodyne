"""
uranodyne.pipeline.hi4pi — HI4PI H I data-cube stitching and cutout engine.

The wide-angle counterpart to skyview.py.  Where skyview.py fetches 2-D optical/IR
cutouts over the network, this module operates on the on-disk HI4PI (Bekhti+ 2016,
A&A 594, A116) 21-cm neutral-hydrogen cubes that are already local to the MWVO hub:

  * whole-sky velocity cubes in CAR / SFL / AIT projection (Galactic frame), and
  * native 20 deg x 20 deg tiles (18 lon x 9 lat = 162-tile grid).

Because "discovery beat download" — the whole-sky cube already covers every tile by
slicing — the primary path is a lazy, memory-mapped cut from the all-sky cube; tile
mosaicking is offered for the cases where native tiles are preferred (higher fidelity
per-tile projection, or all-sky cube offline).

Outputs are FITA-native: a subcube can be reduced to moment layers or a channel stack,
each FITALayer stamped with the PACI Citation-Uncertainty-Anchor-Class triple.

Requires: astropy.  Tile mosaicking additionally requires reproject.
"""

from __future__ import annotations
import os
import glob
import warnings
from pathlib import Path
from dataclasses import dataclass
from typing import List, Optional, Tuple, Union

import numpy as np

from fita.layer import FITALayer
from fita.cube  import FITACube
from . import paci

# ── HI4PI provenance ──────────────────────────────────────────────────────────
HI4PI_CITATION = "HI4PI Collaboration (Bekhti et al. 2016, A&A 594, A116)"
# Native brightness-temperature noise ~ 43 mK per 1.29 km/s channel (all-sky).
HI4PI_TB_RMS_K = 0.043

# ── Local data-location config (override via environment) ──────────────────────
# Whole-sky cubes: FITA_HI4PI_ALLSKY = dir holding {CAR,SFL,AIT}.fits
# Native tiles   : FITA_HI4PI_TILES  = os.pathsep-joined list of tile roots
_DEFAULT_ALLSKY_DIRS = [
    r"I:\001 FRESH External travel\ANIMATION OVERFLOW",
]
_DEFAULT_TILE_DIRS = [
    r"I:\001 FRESH External travel\Galactic Molecular external\HI4Pi Cubes",
    r"I:\002 2 TERABITES",
]
_PROJ_FILES = {"CAR": "CAR.fits", "SFL": "SFL.fits", "AIT": "AIT.fits"}


def _allsky_dirs() -> List[str]:
    env = os.environ.get("FITA_HI4PI_ALLSKY")
    return ([env] if env else []) + _DEFAULT_ALLSKY_DIRS


def _tile_dirs() -> List[str]:
    env = os.environ.get("FITA_HI4PI_TILES")
    return (env.split(os.pathsep) if env else []) + _DEFAULT_TILE_DIRS


def find_allsky(projection: str = "CAR") -> Path:
    """Locate the whole-sky HI4PI cube for the requested projection.

    projection: 'CAR' | 'SFL' | 'AIT'.  Raises FileNotFoundError if absent.
    """
    fname = _PROJ_FILES.get(projection.upper())
    if fname is None:
        raise ValueError(f"projection must be one of {list(_PROJ_FILES)}")
    for d in _allsky_dirs():
        p = Path(d) / fname
        if p.exists():
            return p
    raise FileNotFoundError(
        f"HI4PI all-sky {projection} cube not found. Searched {_allsky_dirs()}; "
        f"set FITA_HI4PI_ALLSKY.")


def find_tiles(pattern: str = "*.fits") -> List[Path]:
    """Return every HI4PI native-tile FITS found under the configured tile roots."""
    out: List[Path] = []
    for d in _tile_dirs():
        if os.path.isdir(d):
            out.extend(Path(p) for p in glob.glob(os.path.join(d, "**", pattern),
                                                   recursive=True))
    return sorted(set(out))


@dataclass
class Subcube:
    """A extracted HI4PI sub-volume: data[chan, lat, lon] + its 3-D WCS."""
    data:  np.ndarray            # float32 (nv, ny, nx), brightness temp [K]
    wcs:   object                # astropy.wcs.WCS (3-D, celestial+spectral)
    vaxis_kms: np.ndarray        # (nv,) LSR radial velocity [km/s]
    header: dict
    bunit: str = "K"

    @property
    def shape(self):
        return self.data.shape


class HI4PICube:
    """Lazy, memory-mapped handle to a whole-sky HI4PI cube.

    The full cube (tens of GB) is never read into RAM: astropy opens it memmapped
    and only the requested (lon, lat, velocity) box is materialised on cutout.
    Use as a context manager or call .close() when done.
    """

    def __init__(self, path: Union[str, Path], projection: str = "CAR"):
        from astropy.io import fits
        from astropy.wcs import WCS
        self.path = Path(path)
        self.projection = projection.upper()
        self._hdul = fits.open(str(self.path), memmap=True)
        self._hdu  = self._hdul[0]
        self.header = self._hdu.header
        self.wcs = WCS(self.header)
        self._cunit3 = (self.header.get("CUNIT3", "m/s") or "m/s").strip().lower()

    # ── context management ────────────────────────────────────────────────────
    def __enter__(self): return self
    def __exit__(self, *a): self.close()
    def close(self):
        try: self._hdul.close()
        except Exception: pass

    @classmethod
    def open_allsky(cls, projection: str = "CAR") -> "HI4PICube":
        return cls(find_allsky(projection), projection=projection)

    # ── velocity helpers ──────────────────────────────────────────────────────
    def _v_to_native(self, v_kms: float) -> float:
        """Convert km/s to the cube's native spectral unit (usually m/s)."""
        return v_kms * 1000.0 if self._cunit3 in ("m/s", "m s-1", "meter / s") else v_kms

    def _native_to_kms(self, v_native: np.ndarray) -> np.ndarray:
        return v_native / 1000.0 if self._cunit3 in ("m/s", "m s-1", "meter / s") else v_native

    # ── the core cutout ───────────────────────────────────────────────────────
    def subcube(
        self,
        glon: float, glat: float, size_deg: float,
        vmin_kms: Optional[float] = None,
        vmax_kms: Optional[float] = None,
        size_lat_deg: Optional[float] = None,
    ) -> "Subcube":
        """Extract a (velocity, lat, lon) sub-volume centred on (glon, glat).

        size_deg is the full lon width (deg); size_lat_deg defaults to size_deg.
        vmin/vmax in km/s (LSR); None keeps the full spectral range.
        Longitude wrap across 0/360 is handled.  For CAR the output WCS is exact;
        for SFL/AIT the column-shifted WCS is approximate — prefer stitch_tiles or
        an explicit reproject for those projections.
        """
        w = self.wcs
        cel = w.celestial
        nv_full, ny_full, nx_full = self._hdu.shape
        half_lon = size_deg / 2.0
        half_lat = (size_lat_deg or size_deg) / 2.0

        cx, cy = (float(v) for v in cel.wcs_world2pix(glon % 360.0, glat, 0))
        dxp, _ = cel.wcs_world2pix((glon + 0.5) % 360.0, glat, 0)
        dxm, _ = cel.wcs_world2pix((glon - 0.5) % 360.0, glat, 0)
        _, dyp = cel.wcs_world2pix(glon % 360.0, glat + 0.5, 0)
        _, dym = cel.wcs_world2pix(glon % 360.0, glat - 0.5, 0)
        ppd_lon = abs(float(dxp) - float(dxm))
        ppd_lat = abs(float(dyp) - float(dym))
        if not (ppd_lon > 0 and ppd_lat > 0):
            raise RuntimeError("degenerate pixel scale at field centre")

        xhw = int(np.ceil(half_lon * ppd_lon)) + 1
        yhw = int(np.ceil(half_lat * ppd_lat)) + 1
        cols = int(round(cx)) - xhw + np.arange(2 * xhw + 1)
        row0 = max(0, int(round(cy)) - yhw)
        row1 = min(ny_full, int(round(cy)) + yhw + 1)

        spec = w.sub(["spectral"])
        def _kpix(v):
            return float(spec.wcs_world2pix([[self._v_to_native(v)]], 0)[0][0])
        k0 = 0 if vmin_kms is None else int(np.floor(_kpix(vmin_kms)))
        k1 = nv_full if vmax_kms is None else int(np.ceil(_kpix(vmax_kms))) + 1
        k0, k1 = max(0, min(k0, k1)), min(nv_full, max(k0, k1))
        if k1 <= k0:
            k0, k1 = 0, nv_full

        cmin, cmax = int(cols.min()), int(cols.max())
        if cmin >= 0 and cmax < nx_full:                       # no wrap — fast slice
            data = np.asarray(self._hdu.data[k0:k1, row0:row1, cmin:cmax + 1],
                              dtype=np.float32)
            col_start = cmin
        else:                                                  # lon wrap — take mod
            full = np.asarray(self._hdu.data[k0:k1, row0:row1, :], dtype=np.float32)
            data = np.take(full, cols % nx_full, axis=2)
            col_start = int(cols[0])

        out = w.deepcopy()
        out.wcs.crpix[0] -= col_start
        out.wcs.crpix[1] -= row0
        out.wcs.crpix[2] -= k0
        kk = np.arange(k0, k1)
        vkms = self._native_to_kms(spec.wcs_pix2world(kk[:, None], 0)[:, 0])
        return Subcube(data=data, wcs=out, vaxis_kms=vkms,
                       header=dict(self.header), bunit=self.header.get("BUNIT", "K"))


# ── moment maps ────────────────────────────────────────────────────────────────
def _dv_kms(sc: "Subcube") -> float:
    if sc.vaxis_kms.size < 2:
        return 1.0
    return float(np.abs(np.median(np.diff(sc.vaxis_kms))))


def moment0(sc: "Subcube") -> Tuple[np.ndarray, object, float]:
    """Velocity-integrated brightness (K km/s) over the subcube's channels.

    Returns (map2d, celestial_wcs, per_pixel_sigma).  The 1-sigma map uncertainty
    is HI4PI_TB_RMS * |dv| * sqrt(n_chan), a MEASURED-class error estimate.
    """
    dv = _dv_kms(sc)
    m0 = np.nansum(sc.data, axis=0).astype(np.float32) * dv
    sigma = HI4PI_TB_RMS_K * dv * np.sqrt(max(sc.data.shape[0], 1))
    return m0, sc.wcs.celestial, float(sigma)


def moment1(sc: "Subcube") -> Tuple[np.ndarray, object]:
    """Intensity-weighted mean LSR velocity (km/s)."""
    w = np.clip(sc.data, 0, None)
    tot = np.nansum(w, axis=0)
    v = sc.vaxis_kms[:, None, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        m1 = np.nansum(w * v, axis=0) / tot
    return m1.astype(np.float32), sc.wcs.celestial


def subcube_to_fita(
    sc: "Subcube",
    name: str = "HI4PI",
    with_moment1: bool = False,
) -> FITACube:
    """Reduce a Subcube to a FITACube of moment layers, PACI-tagged MEASURED."""
    m0, wcs2d, sigma = moment0(sc)
    cube = FITACube(bunit="K km/s", meta={"SOURCE": "HI4PI", "PROC": "moment0"})
    l0 = FITALayer.from_array(m0, name=f"{name}_mom0", wave_cval=0.2110611,
                              stretch_mode="asinh", wcs=wcs2d)
    l0.extra_header["VRANGEKM"] = f"{sc.vaxis_kms.min():.1f},{sc.vaxis_kms.max():.1f}"
    paci.tag_layer(l0, paci.Provenance(HI4PI_CITATION, sigma, paci.MEASURED, "ABS"))
    cube.add_layer(l0)
    if with_moment1:
        m1, _ = moment1(sc)
        l1 = FITALayer.from_array(m1, name=f"{name}_mom1", wave_cval=0.2110611,
                                  stretch_mode="linear", wcs=wcs2d)
        paci.tag_layer(l1, paci.Provenance(HI4PI_CITATION, "MAP", paci.MEASURED, "MAP"))
        cube.add_layer(l1)
    return cube


# ── native-tile mosaicking ─────────────────────────────────────────────────────
def _tile_moment0(path: Union[str, Path],
                  vmin_kms: Optional[float], vmax_kms: Optional[float]):
    """Moment-0 (K km/s) of one native tile with its 2-D celestial WCS."""
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(str(path), memmap=True) as h:
        hdr = h[0].header
        w = WCS(hdr)
        cunit3 = (hdr.get("CUNIT3", "m/s") or "m/s").strip().lower()
        scale = 1000.0 if cunit3 in ("m/s", "m s-1") else 1.0
        spec = w.sub(["spectral"])
        nv = h[0].shape[0]
        k0 = 0 if vmin_kms is None else int(np.floor(
            spec.wcs_world2pix([[vmin_kms * scale]], 0)[0][0]))
        k1 = nv if vmax_kms is None else int(np.ceil(
            spec.wcs_world2pix([[vmax_kms * scale]], 0)[0][0])) + 1
        k0, k1 = max(0, min(k0, k1)), min(nv, max(k0, k1))
        if k1 <= k0:
            k0, k1 = 0, nv
        block = np.asarray(h[0].data[k0:k1], dtype=np.float32)
        vaxis = spec.wcs_pix2world(np.arange(k0, k1)[:, None], 0)[:, 0] / scale
        dv = float(np.abs(np.median(np.diff(vaxis)))) if len(vaxis) > 1 else 1.0
        return np.nansum(block, axis=0) * dv, w.celestial


def stitch_tiles(
    paths: List[Union[str, Path]],
    vmin_kms: Optional[float] = None,
    vmax_kms: Optional[float] = None,
    order: str = "bilinear",
    name: str = "HI4PI_mosaic",
) -> FITACube:
    """Mosaic native HI4PI tiles into one moment-0 FITACube on an optimal WCS.

    Reprojects each tile's velocity-integrated map onto a common celestial frame
    and coadds with footprint weighting (mean in overlaps).  Requires reproject.
    """
    try:
        from reproject import reproject_interp
        from reproject.mosaicking import find_optimal_celestial_wcs, reproject_and_coadd
    except ImportError:
        raise ImportError("pip install reproject")
    tiles = [_tile_moment0(p, vmin_kms, vmax_kms) for p in paths]
    if not tiles:
        raise ValueError("no tiles supplied")
    wcs_out, shape_out = find_optimal_celestial_wcs(
        [(arr, wc) for arr, wc in tiles])
    mosaic, _fp = reproject_and_coadd(
        tiles, wcs_out, shape_out=shape_out,
        reproject_function=reproject_interp,
        match_background=False)
    cube = FITACube(bunit="K km/s", meta={"SOURCE": "HI4PI", "PROC": "tile-mosaic"})
    layer = FITALayer.from_array(mosaic.astype(np.float32), name=name,
                                 wave_cval=0.2110611, stretch_mode="asinh",
                                 wcs=wcs_out)
    layer.extra_header["NTILES"] = len(paths)
    paci.tag_layer(layer, paci.Provenance(
        HI4PI_CITATION, HI4PI_TB_RMS_K, paci.MEASURED, "ABS"))
    cube.add_layer(layer)
    return cube


def cutout(glon: float, glat: float, size_deg: float,
           vmin_kms: Optional[float] = None, vmax_kms: Optional[float] = None,
           projection: str = "CAR", with_moment1: bool = False) -> FITACube:
    """One-call all-sky cutout -> moment FITACube (opens and closes the cube)."""
    with HI4PICube.open_allsky(projection) as c:
        sc = c.subcube(glon, glat, size_deg, vmin_kms, vmax_kms)
    return subcube_to_fita(sc, with_moment1=with_moment1)
