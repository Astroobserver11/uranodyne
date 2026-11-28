# Banding artifact — cause, correction, and honest limits

## What it is
Mosaics are built from pixels whose peak-transmission wavelength falls in a range,
but that peak is generally NOT centered on the spectral feature. A feature is thus
sampled at various points along each pixel's LVF response curve, so the apparent
absorption depth / emission strength varies with sampling wavelength. This produces
curved stripes ("banding") across the mosaic, strongest where the sampling is
furthest from the feature peak (Hora §2.1.2, Fig 2).

## Why it is worse early-mission
With single-pass coverage you cannot choose narrow ranges near the peak everywhere.
After multiple all-sky passes, narrower ranges keep the feature near the response
peak at every point and banding largely vanishes.

## The correction (NOT reproducible from public data)
Hora et al. build average line profiles from JWST NIRSpec spectra of 12 ice sources,
run them through the Tolls et al. Ices SPHEREx simulator, and derive per-pixel
correction factors keyed to each pixel's center wavelength and a feature-shape model.
Their Table 1 correction factors (center / max):
    PAH  1.95 / 4.24
    H2O  1.01 / 1.13
    CO2  1.44 / 2.99
The simulator is not public, so these corrections cannot be reproduced here.

## Honest-reproduction rule
Produce the UNCORRECTED map. State that absolute depths are underestimated
(especially narrow CO2/CO), show residual banding rather than hiding it, and label
the map as structure-only. This matches the phenomena-first stance: the artifact is
a real property of this dataset at this mission stage.

## DR1 status (skill v2)
DR1 delivers two full-sky passes — the "multiple all-sky passes" regime above.
Use the narrow ranges (wavelength_ranges.md) and check residual banding against
the per-pixel centre-wavelength map. The Hora/Tolls correction is still not
public, so the honest-reproduction rule is unchanged: uncorrected, labelled.
