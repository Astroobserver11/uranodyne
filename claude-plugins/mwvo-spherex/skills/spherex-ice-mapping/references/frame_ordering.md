# Frame ordering & per-frame reprojection

## The core hazard
SPHEREx products encode two independent axis-ordering traps. Never trust naive
index/axis order — always reconstruct axes from header metadata.

### 1. Science image frames (the MWVO finding)
There is a ~180-degree rotation plus a shear between SPHEREx detector frames.
The WCS in each L2 MEF describes its own frame correctly, but ONLY if you
reproject each frame independently onto the common target grid. Naive stacking
(assuming a shared pixel grid across frames) records the rotation/shear as
positional error and smears every difference map. Always: read each frame's WCS,
reproject that frame alone, then average in target-grid space.

Use astropy `reproject` (reproject_interp or reproject_exact). This is the same
package Hora et al. use for their slice reprojection and the SPIRE ARC->TAN step.

### 2. PSF calibration cube (the SPIFF finding)
A DIFFERENT instance of the same class. Historical SPHEREx PSF products paired the
per-plane XCTR_n / YCTR_n center cards in y-fast order even though the PSF cube is
x-fast. Selecting a plane by naive index picks the wrong PSF. The fix is to
reconstruct the two detector axes independently from the *_CENTER cards and index
as plane = iy*ncols + ix. See `spiff_psf_selection_reference.py` for the
authoritative implementation, including detector-origin restore order:
  1. SPXORX0 / SPXORY0  (preferred)
  2. CRPIX1A / CRPIX2A  (IRSA alternate WCS)
  3. identity            (fallback)

## Practical rule
For BOTH the image WCS and the PSF cube, derive orientation/axis order from header
content, not from array index convention. Validate a reprojection on a field with
a few known point sources before trusting a full mosaic.
