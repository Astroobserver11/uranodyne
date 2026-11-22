# Optical-depth (tau) map construction

## Definition
tau = ln( F_lambda_C / F_lambda_I )
  F_lambda_C : continuum at the line center, from linear interpolation between
               flanking continuum mosaics.
  F_lambda_I : flux in the mosaic centered on the ice absorption line.

Build the continuum image first (interpolate between the two flanking ranges),
then take the log-ratio per pixel.

## The saturation ceiling (state this every time)
Where the background emission passing through the cloud at line center drops below
the SPHEREx detection limit, the measured line flux is set by FOREGROUND emission,
while the continuum is foreground + background. The line-center measurement is then
contaminated by foreground and tau CANNOT be accurately determined regardless of the
true ice column. Consequently these maps UNDERESTIMATE peak tau once peak tau ~1+.
Feature maps show structure and relative variation, not absolute column, in the
diffuse case.

Exception: toward bright background stars, starlight is detectable even at line
center and foreground is relatively faint and subtractable -> accurate peak tau
along that line of sight. This is why point-source aperture spectra (Stage 6) give
trustworthy tau where diffuse maps saturate.

## Smoothing for comparison
For cross-tracer comparison (e.g. vs 13CO, NICEST A_J, Herschel N_H2), convolve all
maps to a common (coarsest) resolution and mask to a common footprint before
computing correlations. Hora report Spearman rho, not Pearson.
