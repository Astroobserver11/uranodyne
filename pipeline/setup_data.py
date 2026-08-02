"""
uranodyne.pipeline.setup_data — environment & data readiness for the wide-angle hub.

One place to answer "can this machine actually run the wide-angle pipeline on real data?"
Reports which optional packages are present and whether the key data products resolve, and
wraps the one-time Edenhofer fetch.  Nothing here is required to import the pipeline; it is
a pre-flight helper for the ATOP-side data build.
"""

from __future__ import annotations
import importlib.util as _u
import os
from typing import Dict

# optional runtime deps and what they gate
PACKAGES = {
    "astropy":       "core (required)",
    "reproject":     "tile mosaicking, layer reprojection",
    "healpy":        "HEALPix originals (Planck, Edenhofer HEALPix release)",
    "dustmaps":      "EdenhoferCube.from_dustmaps()",
    "spectral_cube": "large CO cube reprojection (ATOP curation side)",
}


def check_packages() -> Dict[str, bool]:
    return {p: (_u.find_spec(p) is not None) for p in PACKAGES}


def check_data() -> Dict[str, bool]:
    """Best-effort existence check of the key data anchors (env-overridable)."""
    from .local_survey import _census_db
    from .hi4pi import _allsky_dirs, _PROJ_FILES
    out = {}
    out["census.sqlite"] = _census_db() is not None
    allsky = False
    for d in _allsky_dirs():
        if any(os.path.exists(os.path.join(d, f)) for f in _PROJ_FILES.values()):
            allsky = True
    out["HI4PI all-sky cube"] = allsky
    out["Edenhofer dir (FITA_EDENHOFER_DIR)"] = bool(
        os.environ.get("FITA_EDENHOFER_DIR") and
        os.path.isdir(os.environ["FITA_EDENHOFER_DIR"]))
    return out


def readiness_report() -> str:
    pk, dt = check_packages(), check_data()
    lines = ["WIDE-ANGLE HUB READINESS", "  packages:"]
    for p, ok in pk.items():
        lines.append(f"    [{'x' if ok else ' '}] {p:<14} {PACKAGES[p]}")
    lines.append("  data:")
    for d, ok in dt.items():
        lines.append(f"    [{'x' if ok else ' '}] {d}")
    missing = [p for p, ok in pk.items() if not ok and p != "astropy"]
    if missing:
        lines.append("  install: pip install " + " ".join(missing))
    return "\n".join(lines)


def fetch_edenhofer() -> bool:
    """Run the one-time dustmaps Edenhofer data fetch. Returns True on success."""
    try:
        from dustmaps import edenhofer as _ed
    except ImportError:
        print("pip install dustmaps first"); return False
    _ed.fetch()
    return True


if __name__ == "__main__":
    print(readiness_report())
