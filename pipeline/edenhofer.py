"""
uranodyne.pipeline.edenhofer — 3D dust extinction volume: line-of-sight integration,
foreground columns, distance-shell FITA export, and the 1.25->2.5 kpc graft.

Edenhofer et al. 2024 (A&A 685, A82; arXiv:2308.01295) reconstruct differential dust
extinction on a heliocentric sphere out to 1.25 kpc (516 log-spaced distance bins, 69 pc
to 1.25 kpc; 14' angular resolution; per-voxel posterior samples).  For the MWVO ISM hub
this volume does two jobs that no 2-D column can:

  1. FOREGROUND columns.  Integrate dA/ds only to a chosen distance d to get the column
     that sits IN FRONT of a background source — the term the X-ray shadow model needs
     (this is what replaces xray_absorption.separate_emission).
  2. DISTANCE structure.  Slice the volume into distance shells -> FITA layers whose
     stereo zdepth IS distance, so the map renders as a phased 3D field for free.

Beyond 1.25 kpc the reconstruction has no constraining stars, so we do NOT extrapolate:
we GRAFT a coarser deep map (Lallement/Vergely, pluggable) as a SCOUTED outer shell whose
uncertainty inflates with distance and whose FITA alpha fades to fog — luminosity fade is
the honest visual encoding of "we trust this less."

Requires astropy; HEALPix volumes need healpy; the dustmaps loader needs the dustmaps pkg.
"""

from __future__ import annotations
import os
import warnings
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np

from fita.layer import FITALayer
from fita.cube  import FITACube
from . import paci
from .xray_absorption import av_to_nh, R_HAV_GUVER_OZEL

# ── constants ───────────────────────────────────────────────────────────────
EDENHOFER_CITATION = "Edenhofer et al. 2024, A&A 685, A82 (arXiv:2308.01295)"
D_MIN_PC  = 69.0        # inner edge of the reconstruction
D_CORE_PC = 1250.0      # outer edge of Edenhofer's constrained volume
# Zhang+2023 unit-extinction -> Johnson A_V. Factor 2.8 is Edenhofer et al. 2024's own
# published recommendation (Zhang+2023 extinction curve, Zenodo 6674521); a wavelength-
# dependent A_lambda/unit is available from that curve if a band other than V is needed.
# PINNED (validated against Edenhofer 2024 & dustmaps docs), not a placeholder.
ZHANG_UNIT_TO_AV = 2.8

_EDENHOFER_DIR_ENV = "FITA_EDENHOFER_DIR"


@dataclass
class DustVolume:
    """A 3D differential-extinction volume in Galactic (l, b, distance).

    density : (nd, ...) per-bin differential extinction in Zhang units, unless
              is_cumulative=True in which case it is cumulative extinction.
    mode    : 'grid' -> spatial axes are (ny, nx) with a 2-D Galactic WCS;
              'healpix' -> spatial axis is (npix,) with hp_nside set.
    sigma   : optional per-voxel posterior std (same shape as density).
    """
    density:      np.ndarray
    distances_pc: np.ndarray
    mode:         str = "grid"
    wcs:          object = None
    hp_nside:     Optional[int] = None
    hp_nested:    bool = False
    sigma:        Optional[np.ndarray] = None
    is_cumulative: bool = False
    citation:     str = EDENHOFER_CITATION

    def cumulative(self) -> np.ndarray:
        return self.density if self.is_cumulative else np.cumsum(self.density, axis=0)

    def _interp_along_distance(self, arr: np.ndarray, d_pc: float) -> np.ndarray:
        dd = self.distances_pc
        d = float(np.clip(d_pc, dd[0], dd[-1]))
        k = int(np.searchsorted(dd, d))
        if k <= 0:
            return arr[0].copy()
        if k >= len(dd):
            return arr[-1].copy()
        f = (d - dd[k - 1]) / (dd[k] - dd[k - 1])
        return (1.0 - f) * arr[k - 1] + f * arr[k]

    def integrated_extinction(self, d_max_pc: float) -> np.ndarray:
        """Cumulative extinction (Zhang units) integrated to d_max_pc -> 2-D map."""
        return self._interp_along_distance(self.cumulative(), d_max_pc)

    def integrated_av(self, d_max_pc: float,
                      unit_to_av: float = ZHANG_UNIT_TO_AV) -> np.ndarray:
        """Cumulative A_V (mag) integrated to d_max_pc -> 2-D map."""
        return self.integrated_extinction(d_max_pc) * unit_to_av

    def _pixel_index(self, glon: float, glat: float):
        if self.mode == "healpix":
            import healpy as hp
            theta = np.radians(90.0 - glat)
            phi = np.radians(glon % 360.0)
            return hp.ang2pix(self.hp_nside, theta, phi, nest=self.hp_nested)
        x, y = self.wcs.wcs_world2pix(glon % 360.0, glat, 0)
        return (int(round(float(y))), int(round(float(x))))

    def los_profile(self, glon: float, glat: float):
        """Return (distances_pc, differential, cumulative) along one sightline."""
        idx = self._pixel_index(glon, glat)
        diff = self.density[(slice(None),) + (idx if isinstance(idx, tuple) else (idx,))]
        cum = np.cumsum(diff) if not self.is_cumulative else diff
        return self.distances_pc, np.asarray(diff), np.asarray(cum)


class EdenhoferCube(DustVolume):
    """DustVolume specialised to the Edenhofer 2024 reconstruction, with loaders."""

    @classmethod
    def synthetic(cls, nd: int = 32, ny: int = 64, nx: int = 64,
                  glon: float = 170.0, glat: float = -16.0, size_deg: float = 20.0):
        """A small, deterministic test volume (no data files needed)."""
        from .local_survey import galactic_tan_wcs
        d = np.geomspace(D_MIN_PC, D_CORE_PC, nd)
        rng = np.random.default_rng(0)
        base = rng.gamma(1.5, 0.02, size=(nd, ny, nx)).astype(np.float32)
        base[nd // 3] *= 6.0                      # a dense shell (mock cloud)
        wcs, _ = galactic_tan_wcs(glon, glat, size_deg, nx)
        return cls(density=base, distances_pc=d, mode="grid", wcs=wcs,
                   sigma=0.3 * base + 0.005)

    @classmethod
    def open_dir(cls, path: Optional[str] = None):
        """Load from a directory of per-distance HEALPix/2-D FITS shells.

        Expects files sortable by distance and a companion 'distances.npy' (pc).
        Kept deliberately thin — adapt to the exact on-disk Edenhofer layout.
        """
        import glob
        from astropy.io import fits
        d = path or os.environ.get(_EDENHOFER_DIR_ENV)
        if not d or not os.path.isdir(d):
            raise FileNotFoundError(
                f"Edenhofer dir not found (set {_EDENHOFER_DIR_ENV}); got {d!r}")
        files = sorted(glob.glob(os.path.join(d, "*.fits")))
        shells = [np.asarray(fits.getdata(f), dtype=np.float32) for f in files]
        vol = np.stack(shells, axis=0)
        dist_file = os.path.join(d, "distances.npy")
        dist = (np.load(dist_file) if os.path.exists(dist_file)
                else np.geomspace(D_MIN_PC, D_CORE_PC, len(shells)))
        mode = "healpix" if vol.ndim == 2 else "grid"
        nside = None
        if mode == "healpix":
            import healpy as hp
            nside = hp.npix2nside(vol.shape[1])
        return cls(density=vol, distances_pc=dist, mode=mode, hp_nside=nside)

    @classmethod
    def from_dustmaps(cls, glon: float, glat: float, size_deg: float,
                      pixels: int = 128, n_dist: int = 64,
                      d_min_pc: float = D_MIN_PC, d_max_pc: float = D_CORE_PC,
                      with_sigma: bool = True):
        """Load an Edenhofer patch via the `dustmaps` package (official access path).

        Queries the differential extinction on a Galactic TAN sky grid at n_dist
        log-spaced distances, returning a grid-mode DustVolume ready for
        to_distance_shells / foreground_nh.  Requires `pip install dustmaps` and the
        one-time Edenhofer data fetch (dustmaps.edenhofer.fetch()).
        """
        try:
            from dustmaps.edenhofer import EdenhoferQuery
        except ImportError as e:
            raise ImportError("pip install dustmaps, then "
                              "dustmaps.edenhofer.fetch()") from e
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        from .local_survey import galactic_tan_wcs
        wcs, (ny, nx) = galactic_tan_wcs(glon, glat, size_deg, pixels)
        yy, xx = np.mgrid[0:ny, 0:nx]
        lon, lat = wcs.wcs_pix2world(xx, yy, 0)
        dist = np.geomspace(d_min_pc, d_max_pc, n_dist)
        q = EdenhoferQuery()
        dens = np.empty((n_dist, ny, nx), dtype=np.float32)
        sig = np.empty_like(dens) if with_sigma else None
        for k, d in enumerate(dist):
            c = SkyCoord(l=lon * u.deg, b=lat * u.deg,
                         distance=d * u.pc, frame="galactic")
            dens[k] = np.asarray(q(c), dtype=np.float32)
            if with_sigma:
                try:
                    sig[k] = np.asarray(q(c, mode="std"), dtype=np.float32)
                except Exception:
                    sig = None; with_sigma = False
        return cls(density=dens, distances_pc=dist, mode="grid", wcs=wcs, sigma=sig)


def foreground_nh(volume: DustVolume, glon: float, glat: float, d_pc: float,
                  unit_to_av: float = ZHANG_UNIT_TO_AV,
                  ratio: float = R_HAV_GUVER_OZEL) -> float:
    """Foreground hydrogen column N_H [cm^-2] in front of distance d_pc.

    THIS is the term the X-ray shadow needs: only the dust nearer than the source
    attenuates it.  Integrates Edenhofer dA/ds to d_pc, converts to A_V, then N_H.
    """
    dist, _, cum = volume.los_profile(glon, glat)
    av = float(np.interp(np.clip(d_pc, dist[0], dist[-1]), dist, cum)) * unit_to_av
    return float(av_to_nh(av, ratio))


# ── fog: confidence-as-alpha past the constrained volume ────────────────────
def confidence_fog_alpha(distances_pc: np.ndarray, d_core: float = D_CORE_PC,
                         fog_length_pc: float = 400.0, floor: float = 0.05) -> np.ndarray:
    """Per-shell alpha in [floor, 1]: 1 inside the constrained core, exponentially
    decaying beyond d_core.  Luminosity fade = honest 'we trust this less' signal.

    fog_length_pc sets how fast trust recedes; floor keeps far shells faintly visible.
    """
    d = np.asarray(distances_pc, dtype=np.float64)
    a = np.ones_like(d)
    beyond = d > d_core
    a[beyond] = np.exp(-(d[beyond] - d_core) / fog_length_pc)
    return np.clip(a, floor, 1.0)


def to_distance_shells(volume: DustVolume, unit_to_av: float = ZHANG_UNIT_TO_AV,
                       d_core: float = D_CORE_PC, fog_length_pc: float = 400.0,
                       step: int = 1, name: str = "EDENHOFER") -> FITACube:
    """Slice a (grid-mode) DustVolume into one FITA layer per distance shell.

    Each layer: flux = differential A_V at that shell; zdepth = normalised distance
    (stereo parallax); alpha = luminance * fog(distance) so shells past d_core fade;
    Anchor Class MEASURED within d_core, SCOUTED beyond.  Per-voxel sigma (if present)
    is carried as the layer uncertainty map for PACI error propagation.
    """
    if volume.mode != "grid":
        raise ValueError("to_distance_shells needs a grid-mode volume (2-D WCS)")
    dd = volume.distances_pc
    fog = confidence_fog_alpha(dd, d_core, fog_length_pc)
    dnorm = (dd - dd.min()) / max(dd.max() - dd.min(), 1e-9)
    cube = FITACube(bunit="mag", meta={"SOURCE": "EDENHOFER", "PROC": "distance-shells"})
    for k in range(0, len(dd), max(step, 1)):
        av_shell = (volume.density[k] * unit_to_av).astype(np.float32)
        lyr = FITALayer.from_array(av_shell, name=f"{name}_d{dd[k]:.0f}pc",
                                   wave_cval=None, stretch_mode="asinh", wcs=volume.wcs)
        lyr.zdepth = float(dnorm[k])
        lyr.set_user_alpha(np.clip(lyr.alpha_float * float(fog[k]), 0, 1))
        lyr.extra_header["DISTANPC"] = float(dd[k])
        lyr.extra_header["FOGALPHA"] = float(fog[k])
        anchor = paci.MEASURED if dd[k] <= d_core else paci.SCOUTED
        unc = None if volume.sigma is None else (volume.sigma[k] * unit_to_av)
        paci.tag_layer(lyr, paci.Provenance(volume.citation,
                       "MAP" if unc is not None else None, anchor,
                       "MAP" if unc is not None else "UNKNOWN"), uncert_map=unc)
        cube.add_layer(lyr)
    return cube


# ── the 1.25 -> 2.5 kpc graft ───────────────────────────────────────────────
def graft_uncertainty(distances_pc: np.ndarray, density: np.ndarray,
                      d_core: float = D_CORE_PC, base_frac: float = 0.5,
                      per_kpc: float = 0.4) -> np.ndarray:
    """Absolute 1-sigma that inflates with distance beyond d_core.

    Relative error = base_frac + per_kpc * (d - d_core)/1000 for d > d_core, i.e. a
    SCOUTED shell that is honestly 50% uncertain at the seam and worse further out.
    """
    d = np.asarray(distances_pc)
    rel = np.where(d > d_core, base_frac + per_kpc * (d - d_core) / 1000.0, 0.0)
    return (rel[:, None, None] if density.ndim == 3 else rel[:, None]) * np.abs(density)


@dataclass
class GraftedVolume(DustVolume):
    d_core: float = D_CORE_PC
    anchor_per_shell: Optional[np.ndarray] = None    # dtype=object strings


def graft_outer_shell(core: DustVolume,
                      outer_provider: Optional[Callable] = None,
                      d_max_pc: float = 2500.0, n_outer: int = 24,
                      graft_name: str = "Lallement/Vergely (graft)") -> GraftedVolume:
    """Extend an Edenhofer core volume to d_max_pc by grafting a coarse outer shell.

    outer_provider(distances_pc, core) -> (density_outer, sigma_outer|None).  If None,
    a conservative prior-fog fallback is used (last core shell, decayed) so the pipeline
    runs without the graft map present — but always tagged SCOUTED with inflated error.
    The outer shells' Anchor Class is SCOUTED; the core keeps its own class (MEASURED).
    """
    d_core = float(core.distances_pc[-1])
    d_out = np.geomspace(d_core * 1.01, d_max_pc, n_outer)
    if outer_provider is not None:
        dens_out, sig_out = outer_provider(d_out, core)
    else:
        tail = core.density[-1]
        dens_out = np.stack([tail * np.exp(-(dd - d_core) / 800.0) for dd in d_out])
        sig_out = None
    dist = np.concatenate([core.distances_pc, d_out])
    dens = np.concatenate([core.density, dens_out.astype(np.float32)], axis=0)
    if sig_out is None:
        sig_out = graft_uncertainty(d_out, dens_out, d_core)
    core_sig = core.sigma if core.sigma is not None else np.zeros_like(core.density)
    sigma = np.concatenate([core_sig, sig_out.astype(np.float32)], axis=0)
    anchor = np.array([paci.MEASURED] * len(core.distances_pc)
                      + [paci.SCOUTED] * len(d_out), dtype=object)
    return GraftedVolume(density=dens, distances_pc=dist, mode=core.mode,
                         wcs=core.wcs, hp_nside=core.hp_nside, sigma=sigma,
                         citation=f"{core.citation} + {graft_name}",
                         d_core=d_core, anchor_per_shell=anchor)


def kinematic_distance_flat(glon_deg: float, v_lsr_kms: float,
                            R0_kpc: float = 8.15, V0_kms: float = 236.0) -> float:
    """Near kinematic distance (pc) for a flat rotation curve — seam validator.

    Compares an independent CO/HI cloud velocity to where the dust wall sits, so the
    grafted outer shell is checked against kinematics rather than trusted blindly.
    Returns the near solution; NaN if geometry is degenerate.
    """
    l = np.radians(glon_deg)
    denom = (V0_kms * np.sin(l))
    if abs(denom) < 1e-6:
        return float("nan")
    # v_lsr = R0 sin l (V0/R - Omega0);  solve for R then distance (near root).
    Omega0 = V0_kms / R0_kpc
    R = (R0_kpc * V0_kms * np.sin(l)) / (v_lsr_kms + Omega0 * R0_kpc * np.sin(l))
    disc = R ** 2 - (R0_kpc * np.sin(l)) ** 2
    if disc < 0:
        return float("nan")
    d_kpc = R0_kpc * np.cos(l) - np.sqrt(disc)
    if d_kpc <= 0 or abs(np.sin(l)) < 0.17:      # anticenter (|l-180|<~10 deg): degenerate
        return float("nan")
    return d_kpc * 1000.0


def foreground_nh_map(volume: DustVolume, d_pc: float,
                      unit_to_av: float = ZHANG_UNIT_TO_AV,
                      ratio: float = R_HAV_GUVER_OZEL) -> np.ndarray:
    """2-D foreground N_H [cm^-2] map integrated to distance d_pc — the absorber
    field consumed by MultiWavelengthAbsorptionModel.run_multiphase(edenhofer_fg=...)."""
    return av_to_nh(volume.integrated_av(d_pc, unit_to_av), ratio)


# ── Lallement/Vergely graft provider (Cartesian dust cube) ──────────────────
def _trilinear_xyz(data: np.ndarray, origin_pc, voxel_pc,
                   x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Trilinear sample of a Cartesian cube data[z,y,x]; out-of-cube -> NaN."""
    nz, ny, nx = data.shape
    fx = (x - origin_pc[0]) / voxel_pc[0]
    fy = (y - origin_pc[1]) / voxel_pc[1]
    fz = (z - origin_pc[2]) / voxel_pc[2]
    i0 = np.floor(fx).astype(int); j0 = np.floor(fy).astype(int); k0 = np.floor(fz).astype(int)
    valid = (i0 >= 0) & (i0 + 1 < nx) & (j0 >= 0) & (j0 + 1 < ny) & (k0 >= 0) & (k0 + 1 < nz)
    i0c = np.clip(i0, 0, nx - 2); j0c = np.clip(j0, 0, ny - 2); k0c = np.clip(k0, 0, nz - 2)
    tx = np.clip(fx - i0c, 0, 1); ty = np.clip(fy - j0c, 0, 1); tz = np.clip(fz - k0c, 0, 1)
    out = np.zeros_like(fx, dtype=np.float64)
    for dk in (0, 1):
        for dj in (0, 1):
            for di in (0, 1):
                w = ((tx if di else 1 - tx) * (ty if dj else 1 - ty) * (tz if dk else 1 - tz))
                out += w * data[k0c + dk, j0c + dj, i0c + di]
    out[~valid] = np.nan
    return out


def make_cartesian_provider(data: np.ndarray, origin_pc, voxel_pc,
                            value_is_av: bool = True,
                            unit_to_av: float = ZHANG_UNIT_TO_AV,
                            sigma_cube: Optional[np.ndarray] = None) -> Callable:
    """Build an outer_provider(d_out, core) from a heliocentric Cartesian dA/ds cube.

    data[z,y,x] holds differential extinction (mag/pc if value_is_av, i.e. A_V/pc, as
    Lallement/Vergely EXPLORE do).  The provider returns PER-BIN increments on the same
    Zhang-unit scale as the Edenhofer core (A_V/pc -> /unit_to_av, x bin width), so the
    grafted shells integrate consistently with the core when cumsum'd.
    """
    origin = np.asarray(origin_pc, float); voxel = np.asarray(voxel_pc, float)

    def provider(d_out: np.ndarray, core: DustVolume):
        if core.mode != "grid":
            raise ValueError("Cartesian provider needs a grid-mode core")
        ny, nx = core.density.shape[1:]
        yy, xx = np.mgrid[0:ny, 0:nx]
        lon, lat = core.wcs.wcs_pix2world(xx, yy, 0)
        cl = np.cos(np.radians(lon)); sl = np.sin(np.radians(lon))
        cb = np.cos(np.radians(lat)); sb = np.sin(np.radians(lat))
        d_core = float(core.distances_pc[-1])
        dens = np.empty((len(d_out), ny, nx), dtype=np.float32)
        sig = np.empty_like(dens) if sigma_cube is not None else None
        prev = d_core
        for m, d in enumerate(d_out):
            dbin = max(float(d) - prev, 0.0); prev = float(d)
            x = d * cb * cl; y = d * cb * sl; z = d * sb
            dav_ds = _trilinear_xyz(data, origin, voxel, x, y, z)
            inc_av = np.nan_to_num(dav_ds) * dbin
            dens[m] = (inc_av / (unit_to_av if value_is_av else 1.0)).astype(np.float32)
            if sig is not None:
                s = _trilinear_xyz(sigma_cube, origin, voxel, x, y, z)
                sig[m] = (np.nan_to_num(s) * dbin /
                          (unit_to_av if value_is_av else 1.0)).astype(np.float32)
        return dens, sig
    return provider


def lallement_provider(fits_path: str, origin_pc=None, voxel_pc=None,
                       value_is_av: bool = True, sigma_path: Optional[str] = None):
    """outer_provider from a Lallement/Vergely EXPLORE Cartesian FITS cube.

    Geometry is taken from CRVAL/CDELT/CRPIX if present, else from origin_pc/voxel_pc.
    Pass the result to graft_outer_shell(core, outer_provider=...).
    """
    from astropy.io import fits
    with fits.open(fits_path, memmap=True) as h:
        data = np.asarray(h[0].data, dtype=np.float32); hdr = h[0].header
    if origin_pc is None or voxel_pc is None:
        try:
            vox = [hdr[f"CDELT{i}"] for i in (1, 2, 3)]
            org = [hdr[f"CRVAL{i}"] - (hdr[f"CRPIX{i}"] - 1) * hdr[f"CDELT{i}"]
                   for i in (1, 2, 3)]
            voxel_pc = voxel_pc or vox; origin_pc = origin_pc or org
        except KeyError as e:
            raise ValueError("cube geometry not in header; pass origin_pc/voxel_pc") from e
    sig = np.asarray(fits.getdata(sigma_path), np.float32) if sigma_path else None
    return make_cartesian_provider(data, origin_pc, voxel_pc, value_is_av,
                                   sigma_cube=sig)
