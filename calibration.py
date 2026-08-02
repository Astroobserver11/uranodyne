"""
FITA instrument calibration engine.

Converts raw pixel values to physical flux density [Jy] or
[erg/s/cm²/Hz] using instrument parameters sourced from:
  1. FITS headers (PHOTFLAM, PHOTZPT, EXPTIME, BUNIT, TELESCOP, INSTRUME, FILTER)
  2. Built-in instrument database (fita/instrument_db/instruments.json)
  3. User-supplied calibration config files

SED validity chain
------------------
  raw pixel value
    → divide by EXPTIME          (e-/s or ADU/s)
    → multiply by pixel_area_sr  (for surface-brightness instruments, MJy/sr → Jy/pixel)
    → apply PHOTFLAM or zero-point → erg/s/cm²/Å or Jy
    → store in FITALayer.flux_data with BUNIT="Jy" or "erg/s/cm2/Angstrom"

The calibrated flux is NEVER the display luminosity.  The display luminosity
is derived separately by the alpha pipeline.
"""

from __future__ import annotations
import json
import warnings
from pathlib import Path
from typing import Optional, Dict, Any, Tuple

import numpy as np

try:
    from astropy import units as u
    from astropy.io import fits
    _ASTROPY = True
except ImportError:
    _ASTROPY = False

_DB_PATH = Path(__file__).parent / "instrument_db" / "instruments.json"


# ── Instrument database ───────────────────────────────────────────────────────

class InstrumentDB:
    """
    Registry of photometric calibration parameters indexed by
    'TELESCOPE/INSTRUMENT/FILTER' keys.

    The database ships with common space and ground missions.
    Users extend it via load_user_config() or add_entry().
    """

    def __init__(self):
        self._db: Dict[str, Dict] = {}
        if _DB_PATH.exists():
            with open(_DB_PATH) as f:
                raw = json.load(f)
            for k, v in raw.items():
                if not k.startswith("_"):
                    self._db[k.upper()] = v

    def lookup(
        self,
        telescope: str = "",
        instrument: str = "",
        filter_name: str = "",
        key: Optional[str] = None,
    ) -> Optional[Dict]:
        """
        Find calibration entry.  Tries exact 'TEL/INST/FILT' key first,
        then 'INST/FILT', then 'FILT' alone.
        """
        candidates = [
            f"{telescope}/{instrument}/{filter_name}".upper().strip("/"),
            f"{instrument}/{filter_name}".upper().strip("/"),
            filter_name.upper(),
        ]
        if key:
            candidates.insert(0, key.upper())
        for c in candidates:
            if c in self._db:
                return self._db[c]
        return None

    def from_header(self, header) -> Optional[Dict]:
        """Attempt lookup using FITS header keywords."""
        tel    = str(header.get("TELESCOP", "")).strip()
        inst   = str(header.get("INSTRUME", "")).strip()
        filt   = str(header.get("FILTER",   header.get("FILTER1", header.get("FILTNAM", "")))).strip()
        return self.lookup(tel, inst, filt)

    def add_entry(self, key: str, entry: Dict) -> None:
        self._db[key.upper()] = entry

    def load_user_config(self, path: str | Path) -> None:
        """Load a user JSON calibration file and merge into the database."""
        with open(path) as f:
            user = json.load(f)
        for k, v in user.items():
            if not k.startswith("_"):
                self._db[k.upper()] = v
        print(f"Loaded {len(user)} entries from {path}")

    def save_user_config(self, path: str | Path) -> None:
        with open(path, "w") as f:
            json.dump(self._db, f, indent=2)

    @property
    def keys(self):
        return list(self._db.keys())


# shared singleton
_INSTRUMENT_DB = None

def get_db() -> InstrumentDB:
    global _INSTRUMENT_DB
    if _INSTRUMENT_DB is None:
        _INSTRUMENT_DB = InstrumentDB()
    return _INSTRUMENT_DB


# ── Unit conversion helpers ───────────────────────────────────────────────────

def erg_per_cm2_s_A_to_jy(
    flux_erg: np.ndarray,
    wavelength_m: float,
) -> np.ndarray:
    """Convert erg/s/cm²/Å → Jy using f_ν = f_λ * λ² / c."""
    lam_cm = wavelength_m * 1e2
    c_cm   = 2.997924e10
    jy = flux_erg * (lam_cm ** 2) / c_cm * 1e23
    return jy.astype(np.float32)


def mjy_sr_to_jy_pixel(
    flux_mjy_sr: np.ndarray,
    pixel_scale_arcsec: float,
) -> np.ndarray:
    """Convert MJy/sr surface brightness → Jy/pixel."""
    pix_sr = (pixel_scale_arcsec / 206265.0) ** 2
    return (flux_mjy_sr * pix_sr * 1e6).astype(np.float32)


def dn_to_jy(
    dn: np.ndarray,
    jy_per_dn: float,
    exptime: float = 1.0,
) -> np.ndarray:
    return (dn * jy_per_dn / exptime).astype(np.float32)


# ── Header-driven calibration ─────────────────────────────────────────────────

class FluxCalibrator:
    """
    Converts a raw FITALayer's flux_data to physical Jy using all available
    calibration information.

    Priority:
      1. HST PHOTFLAM + PHOTZPT keywords
      2. Instrument DB entry
      3. BUNIT parsing (MJy/sr, Jy/pixel, etc.)
      4. Identity (already in Jy or calibrated)
    """

    def __init__(self, db: Optional[InstrumentDB] = None):
        self.db = db or get_db()

    def calibrate(
        self,
        flux_raw: np.ndarray,
        header: Optional[Any] = None,
        instrument_key: Optional[str] = None,
        wave_m: Optional[float] = None,
        exptime: float = 1.0,
        verbose: bool = True,
    ) -> Tuple[np.ndarray, str, Dict]:
        """
        Returns (flux_jy, calibration_note, metadata_dict).

        flux_jy:           float32 array in Jy
        calibration_note:  human-readable description of method used
        metadata_dict:     keys suitable for FITS header FITA_CAL* keywords
        """
        meta = {}
        note = "unknown"

        # 1. Try HST PHOTFLAM route
        if header is not None and "PHOTFLAM" in header:
            photflam = float(header["PHOTFLAM"])
            exptime  = float(header.get("EXPTIME", exptime))
            wav_m    = wave_m or header.get("PHOTPLAM", 0) * 1e-10  # PHOTPLAM in Å
            flux_cal = flux_raw * photflam
            flux_jy  = erg_per_cm2_s_A_to_jy(flux_cal, max(wav_m, 1e-10))
            note = f"HST PHOTFLAM={photflam:.3e}, PHOTPLAM={wav_m*1e9:.1f}nm"
            meta = {"CALTYPE": "PHOTFLAM", "PHOTFLAM": photflam}
            return flux_jy.astype(np.float32), note, meta

        # 2. Try instrument DB
        entry = None
        if instrument_key:
            entry = self.db.lookup(key=instrument_key)
        if entry is None and header is not None:
            entry = self.db.from_header(header)

        if entry is not None:
            bunit = entry.get("bunit_raw", "").lower()
            pscale = entry.get("pixel_scale_arcsec", 1.0)
            wav_m  = wave_m or entry.get("pivot_wavelength_m", 1e-6)

            if "mjy/sr" in bunit:
                flux_jy = mjy_sr_to_jy_pixel(flux_raw, pscale)
                note = f"MJy/sr → Jy/pixel via pixel_scale={pscale}arcsec (DB: {instrument_key})"
                meta = {"CALTYPE": "MJYSR", "PIXSCALE": pscale}

            elif "jy/pixel" in bunit or "jy" in bunit:
                flux_jy = flux_raw.astype(np.float32)
                note = f"Already in Jy (DB: {instrument_key or 'matched'})"
                meta = {"CALTYPE": "DIRECT_JY"}

            elif "erg" in bunit and "angstrom" in bunit:
                flux_jy = erg_per_cm2_s_A_to_jy(flux_raw, wav_m)
                note = f"erg/s/cm^2/Å → Jy at {wav_m*1e9:.1f}nm"
                meta = {"CALTYPE": "ERG_PER_A"}

            elif entry.get("jy_per_dn") is not None:
                flux_jy = dn_to_jy(flux_raw, entry["jy_per_dn"], exptime)
                note = f"DN × {entry['jy_per_dn']:.3e} Jy/DN"
                meta = {"CALTYPE": "JY_PER_DN", "JYPERDN": entry["jy_per_dn"]}

            else:
                # apply AB zero-point if available
                abzpt = entry.get("abmag_zpt")
                if abzpt is not None and exptime > 0:
                    # flux_jy = 3631 * 10^(-0.4 * (abmag - abzpt))
                    # abmag = abzpt - 2.5*log10(flux_raw/exptime)
                    eps = 1e-30
                    rate = np.clip(flux_raw / exptime, eps, None)
                    abmag = abzpt - 2.5 * np.log10(rate)
                    flux_jy = (3631.0 * 10 ** (-0.4 * abmag)).astype(np.float32)
                    note = f"AB zero-point {abzpt:.3f} → Jy"
                    meta = {"CALTYPE": "ABZPT", "ABZPT": abzpt}
                else:
                    flux_jy = flux_raw.astype(np.float32)
                    note = "No calibration found — raw values passed through"
                    meta = {"CALTYPE": "NONE"}
            return flux_jy, note, meta

        # 3. Parse BUNIT header
        if header is not None:
            bunit = str(header.get("BUNIT", "")).lower()
            if "mjy/sr" in bunit:
                pscale = abs(header.get("CDELT1", 1.0)) * 3600.0
                flux_jy = mjy_sr_to_jy_pixel(flux_raw, pscale)
                note = f"Header BUNIT=MJy/sr, pixel_scale={pscale:.3f}arcsec"
                meta = {"CALTYPE": "HEADER_MJYSR"}
                return flux_jy.astype(np.float32), note, meta
            elif "jy" in bunit:
                return flux_raw.astype(np.float32), "Header BUNIT=Jy", {"CALTYPE": "DIRECT_JY"}

        if verbose:
            warnings.warn(
                "No calibration path found — flux_data passed through unchanged. "
                "Check that PHOTFLAM/BUNIT/INSTRUME/FILTER are present or supply an instrument_key.",
                stacklevel=2,
            )
        return flux_raw.astype(np.float32), "uncalibrated", {"CALTYPE": "NONE"}


# ── Calibration validity report ───────────────────────────────────────────────

def calibration_report(layers: list, db: Optional[InstrumentDB] = None) -> str:
    """
    Print a formatted calibration validity table for a list of FITALayer objects.
    Shows which layers have known photometric calibration and flags problems.
    """
    db = db or get_db()
    lines = [
        "FITA Calibration Validity Report",
        "=" * 70,
        f"{'ID':>3}  {'Name':<22}  {'Wave(nm)':>9}  {'BUNIT':<18}  {'Status'}",
        "-" * 70,
    ]
    for l in layers:
        wave = f"{l.wave_cval*1e9:.1f}" if l.wave_cval else "    ?"
        bunit = l.extra_header.get("BUNIT", l.extra_header.get("bunit", "?"))
        caltype = l.extra_header.get("CALTYPE", "?")
        fmin = f"{l.flux_min:.3g}" if l.flux_min is not None else "?"
        fmax = f"{l.flux_max:.3g}" if l.flux_max is not None else "?"
        status = "OK" if caltype not in ("NONE", "?", "") else "UNCALIBRATED"
        lines.append(
            f"{l.layer_id:>3}  {l.name:<22}  {wave:>9}  {bunit:<18}  {status}"
        )
    lines.append("=" * 70)
    report = "\n".join(lines)
    print(report)
    return report
