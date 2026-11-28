# Aperture photometry for extended and point sources

The L3 catalog tool is for reference-catalog point sources only. For extended ISM
emission, sources not in the reference catalog, or crowded/complex-background fields,
use aperture photometry on the REPROJECTED SLICE images (Stage 3 output), following
Hora §2.2.2.

## Procedure
1. User selects aperture location and size.
2. User selects a nearby OFF-SOURCE region representative of the local background.
   Do NOT use a standard annulus — Galactic-plane fields are too crowded and the
   background is structured. A local user-chosen patch is the correct estimator.
3. Background = median of the off-source region. Subtract from the on-source
   aperture at each wavelength slice.
4. If the source aperture contains any pixel flagged bad in a slice, DROP that
   photometric point (do not include it in the spectrum).
5. Record the per-slice center wavelength for each retained point, so each
   measurement is placed correctly in wavelength.

## Deriving tau spectra
Fit a continuum for wavelengths > 2.5 um, then compute tau per point. For the broad
H2O feature the peak is fairly well recovered; for narrow CO2/CO apply the (public-
data-unavailable) correction factors for absolute values, else report as lower
limits. This yields the Fig 5 / Fig 6-style per-source tau used to color-code point
maps (H2O tau, CO2 tau, and the H2O-vs-CO2 relative-strength classification).
