# Masking — the two-mask principle

Authoritative source: SPIFF `single_fit.py` (jgagneastro/SPIFF, MIT), with the
active bit-set marked "IRSA Helpdesk recommended".

## Why two masks
Every product here is a small difference of larger numbers. A single unmasked
contaminant in either the line or continuum image propagates into a fake tau or a
fake emission knot. But a pixel's status is role-dependent: for a source fit you
KEEP source flux; for a background estimate you must REMOVE it or the median is
pulled up and you over-subtract. Hence two masks from the same flag plane.

## L2 flag plane
The flags live in HDU[2] of each L2 MEF. Each pixel is a uint32 bitmask. Bit
positions (MP dict):

    OVERFLOW=1  SUR_ERROR=2  NONFUNC=6  DICHROIC=7  MISSING_DATA=9
    HOT=10  COLD=11  FULLSAMPLE=12  PHANMISS=14  NONLINEAR=15
    PERSIST=17  OUTLIER=19  SOURCE=21   (TRANSIENT also referenced)

Test with:  bit(n) = (1 << n);  masked = (flags.astype(uint32) & BITS) != 0

## The two bit sets (IRSA-Helpdesk-recommended)

Fit / signal mask — detector-untrustworthy pixels only:
    BAD_BITS = SUR_ERROR | NONFUNC | MISSING_DATA | HOT | COLD | NONLINEAR | PERSIST

Background mask — the above plus astrophysical signal and outliers:
    BAD_BITS_BCG = BAD_BITS | OVERFLOW | TRANSIENT | SOURCE | OUTLIER

Note SOURCE and OUTLIER are ONLY in the background mask. That is the crux: real
source flux is signal for the fit but contaminant for the background.

## Background estimate
Median over pixels NOT in BAD_BITS_BCG within a local box. SPIFF uses
box_size_bcg_subtract = 15 px. Use nanmedian and require finite pixels.

## The over-mask fallback (mandatory for ISM fields)
The official masks are deliberately conservative and can be too large in bright
extended emission or near bright stars — exactly the LDN 896 / LDN 935 regime.
If flag-masking leaves zero usable background pixels, SPIFF auto-toggles
no-masking for the background estimate and retries rather than returning NaN.
Replicate this. Pseudocode:

    good = finite & ~mask_bcg
    if good.sum() == 0:
        good = finite            # drop flag masking, keep only finite requirement
    bkg = nanmedian(a[good])

## Mosaic-stage masking (Hora)
Independently of the per-source masks above, at the mosaic-averaging stage apply
sigma-rejection where a pixel has >=3 samples, to remove cosmic rays, satellite
tracks, and dead pixels not caught by flags. In aperture photometry, if a source
aperture contains any bad-flagged pixel in a slice, drop that spectral point
entirely rather than letting it bias the spectrum.

## DR1 additions (live-verified 2026-11-28)
DR1 FLAGS headers declare bits as MSKNnnnn (name) / MSKDnnnn (description) —
read them per file rather than trusting a hard-coded table. New bits:

    CROSSTALK=20  GHOST=22  GHOST_FPA=23  GHOST_EXT=24  STREAK=25
    BLOOM=26  SNOWBALL=27  HALO=28

These mark false light, never sky signal: add them to BOTH masks for diffuse
ISM mapping (ARTIFACT_BITS in uranodyne/pipeline/irsa.py).

Tiered fallback (replaces the single-step fallback above for DR1): in Rho Oph
cutouts SOURCE is set on 100% of pixels, so:
  1. full background mask;
  2. drop only SOURCE/OUTLIER, keep detector + artifact + OVERFLOW/TRANSIENT bits;
  3. finite pixels only (last resort, log a warning).
