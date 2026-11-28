# Feature and continuum wavelength ranges (Hora et al. 2026)

SPHEREx spectral resolution R ~ 35-130, varying with band. Ranges are chosen wide
enough to avoid spatial gaps (~ the LVF pixel response width) but that width is the
root cause of banding (see banding.md). Record each pixel's actual center
wavelength when slicing.

## 3-color composites
CygX (Fig 1):   blue 1.1-1.22 um | green 2.8-3.20 um (contains H2O) | red 4.75-5.1 um
LDN 935 (Fig 6): centers 0.83 (blue), 3.11 (green), 4.82 (red) um

## Ice absorption (tau maps)
H2O ice   : line center 3.05 um (broad; several resolution elements wide)
CO2 ice   : line center 4.27 um (narrow relative to R -> under-sampled)
CO ice    : line center 4.67 um (narrow; often too poorly sampled early-mission)
Continuum : linear interpolation between flanking line-free ranges either side of
            the feature; tau = ln(F_cont / F_line).

## Emission features (continuum-subtracted)
PAH 3.28 um : feature range 3.24-3.34 um; continuum images centered 2.77 and 3.85 um,
              linearly interpolated to 3.28 um, then subtracted.
Bra 4.05 um : narrow range 4.03-4.08 um (Fig 10 used 4.03-4.08).
H2 lines    : e.g. 4.18 um 0-0 S(11), 4.41 um 0-0 S(10), 4.695 um 0-0 S(9) (Fig 12).

## Notes
- Broad H2O peak is fairly well recovered; narrow CO2/CO peaks are underestimated
  and REQUIRE correction factors (unavailable publicly) for absolute values.
- Pf-gamma 3.297 um can contaminate the 3.28 um PAH band; estimate its contribution
  from Pf-beta / Brackett lines if quantitative PAH flux is needed.
- assets/spherex_bins.csv gives the 102-channel centers/widths for grid alignment.

## DR1 narrow ranges (skill v2)
With two passes, sample each feature near the LVF response peak. Starting points
(uranodyne/pipeline/irsa.py::FEATURES_DR1_NARROW); widen locally only where the
coverage map shows gaps:

| Feature | QR2 / Hora range | DR1 narrow range |
|---|---|---|
| H2O ice 3.05 um | 2.80-3.20 | 2.98-3.12 |
| CO2 ice 4.27 um | 4.20-4.34 | 4.24-4.30 |
| CO ice 4.67 um  | 4.60-4.74 | 4.64-4.70 |
| PAH 3.28 um     | 3.24-3.34 | 3.26-3.31 |
| Bra 4.05 um     | 4.03-4.08 | unchanged |

These are MWVO starting values, not published by Hora et al. Narrower ranges
reduce banding but do not correct it — still label tau uncorrected.
