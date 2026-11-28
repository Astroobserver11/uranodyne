# IRSA Level-2 discovery and retrieval

## Source
SPHEREx L2 spectral images, public at IRSA:
  https://irsa.ipac.caltech.edu/Missions/spherex.html
- **Default: DR1** — SIA2 collection `spherex_dr1` (all-sky cube: `spherex_dr1_cube`).
- QR2 (`spherex_qr2`) is no longer served (live check 2026-11-28); QR3
  (`spherex_qr3`) remains. Never mix releases in one mosaic.
- L2 cutouts `<access_url>?center=<ra>,<dec>&size=<deg>` verified (10' ~ 4 MB vs
  ~63 MB full frame). The cube (HPX tiles) has no cutout service: HTTP 422.
Explanatory Supplement (Akeson et al. 2025b) documents L2 characteristics.

## Discovery
    from astroquery.ipac.irsa import Irsa
    Irsa.query_sia(pos=(coord, radius), collection='spherex_dr1')
Implemented in uranodyne/pipeline/irsa.py::discover_spherex.
Query for L2 images overlapping the target (l,b) box via IRSA TAP (ADQL) or SIA2,
using astroquery.ipac.irsa or pyvo. This is the same front-end SPIFF's `spiff-lv2`
uses (TAP / SIA2 -> DataLink -> FITS). For each hit you get an access URL to the
L2 MEF.

## Retrieval strategy
- Prefer cutouts around the target region over full-frame downloads (~99% storage
  reduction): IRSA on-the-fly `<access_url>?center=<ra>,<dec>&size=<deg>` or
  anonymous S3 byte-range reads.
- Fall back to full L2 MEF only when the whole frame is needed.
- L2 MEF structure: HDU[0] primary/header, image extension (surface brightness in
  MJy/sr), variance extension, flags extension (HDU[2]), and a predicted-zodiacal-
  light plane. Subtract the shipped zodi prediction before continuum work.
- Transient TAP/SIA2/DataLink/download failures are common; re-running the same
  query usually clears them. Build in retries.

## Coverage note
QR fields were mostly single-coverage. DR1 has two full-sky passes, so most fields
have >=2 samples, but coverage is uneven. Always produce a coverage map; expect
undefined pixels and artifacts; do not interpolate them away silently.
