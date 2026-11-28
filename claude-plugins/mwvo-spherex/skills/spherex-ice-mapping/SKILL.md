---
name: spherex-ice-mapping
description: >-
  Build wide-field, continuum-subtracted spectral line maps and ice optical-depth
  maps from SPHEREx Level-2 images — DR1 (Data Release 1, two full-sky passes,
  collection spherex_dr1) by default, QR3 for comparison (QR2 is no longer served) — following the Hora et al. (2026) method
  for H2O (3.05um), CO2 (4.27um), CO (4.67um) ice absorption and 3.28um PAH / Bra /
  H2 emission across ISM dark clouds (LDN 896, LDN 935, Cygnus X). Use this skill
  whenever the task involves SPHEREx L2 spectral images, ice absorption or optical-depth
  (tau) maps, continuum-subtracted line mosaics, per-pixel peak-wavelength slicing,
  reprojecting SPHEREx frames onto a common WCS, aperture photometry of extended ISM
  emission, the SPHEREx DR1 all-sky cube (spherex_dr1_cube), or validating an MWVO
  approximation against the SSDC pipeline. Trigger it
  even when the user only says "make an ice map", "reproduce Hora Figure 4/6", "build a
  PAH map for this dark cloud", "mosaic these SPHEREx exposures", or "why is my line map
  striped" — the banding artifact, the two-mask background rule, and the frame-ordering
  hazard are easy to get wrong and this skill exists to get them right.
---

# SPHEREx Ice & PAH Spectral Line Mapping

Reproduce the SPHEREx wide-field spectral-feature mapping of Hora et al. (2026,
ApJ; arXiv:2603.12390) from public Level-2 images at IRSA — **SPHEREx DR1** by
default (released Nov 2026; see "DR1 upgrade" below). QR2, Hora's own input, is
no longer served; use QR3 or DR1 and state the difference. The deliverables
are continuum-subtracted line-emission mosaics (3.28um PAH, Bra, H2) and peak
optical-depth (tau) maps for interstellar ices (H2O, CO2, CO).

**Phenomena-first stance (read before writing any code).** Every quantity this
skill produces is a *small difference of larger numbers* — a background-subtracted
flux, a line-minus-continuum intensity, or tau = ln(F_continuum / F_line).
Differences amplify every contaminant, mis-registration, and sampling error in the
inputs. The whole method is disciplined about protecting the difference, not about
producing a pretty image. Do not reify the mosaic: it is a model of the sky built
from off-center spectral samples, and its artifacts (banding, single-coverage gaps)
are real features of *this dataset at this mission stage*, not noise to be hidden.
When in doubt, produce the uncorrected map and label its limitations honestly.

## DR1 upgrade (skill v2, 2026-11) — read this first

SPHEREx DR1 changes what is possible. Full detail and confidence tags in
`references/dr1_changes.md`; the short version:

1. **Default input is now DR1 L2** (`collection='spherex_dr1'`). Do **not** mix DR1
   with QR frames in one mosaic — DR1 is reprocessed and its calibration supersedes
   the QRs. `spherex_qr2` (Hora's input) is no longer served by IRSA; exact
   reproduction of Hora's figures now means QR3 or DR1 with a stated difference.
2. **Two full-sky passes → narrower wavelength ranges.** Most fields now have
   >=2 coverages (many >=3), so each feature can be sampled near the LVF response
   peak almost everywhere. Hora's own analysis says banding "largely vanishes" in
   that regime. Try the narrow ranges in `references/wavelength_ranges.md` first;
   fall back to the wide QR2 ranges only where coverage maps show gaps.
3. **Sigma-rejection now applies widely** (needs >=3 samples). Always output the
   coverage map with the mosaic so reviewers can see where it did and did not.
4. **Banding correction is still not public.** Narrow ranges *reduce* banding;
   they do not *correct* it. Keep reporting tau as **uncorrected**.
5. **The DR1 all-sky cube exists** (`spherex_dr1_cube`, 102 channels). It does not
   overturn "the method is NOT a cube pipeline": a regularised cube co-adds LVF
   pixels centred at different wavelengths, i.e. banding is baked in where you
   cannot see or control it. Use the cube for **quick-look, context images
   (MWVO IWW/WWA) and blink frames**; build tau maps from L2 exposures. Revisit
   only if the DR1 cube documentation shows per-channel response is controlled.
6. **UranoDyne implements this skill** in `uranodyne/pipeline/irsa.py`
   (discover -> cutout -> read L2 with lambda map -> two masks -> per-frame reproject ->
   sigma-clipped mosaic -> tau/emission with `uncorrected=True`). Prefer calling it over
   re-implementing; the scaffold `scripts/spherex_linemap.py` mirrors it standalone.

7. **Live-verified DR1 details (2026-11-28)** — must-knows:
   - Disable SIP on the spectral WCS (`wcs_w.sip = None`) or lambda shifts ~20% of a channel.
   - The spectral WCS also gives per-pixel **bandwidth** (axis 2) — record it.
   - New artifact flags (GHOST*, STREAK, BLOOM, SNOWBALL, HALO, CROSSTALK): exclude
     from both masks for diffuse ISM work; read bit names from `MSKNnnnn` keywords.
   - In nebular fields SOURCE can flag 100% of pixels: relax SOURCE/OUTLIER first,
     keep detector + artifact bits, and only then fall back to finite-only.
   - The cube is HPX HiPS tiles with no cutout service; read planes remotely.
   Details: `references/dr1_changes.md`.

## The method is NOT a cube pipeline

A common wrong instinct is to build a regularized (RA, Dec, lambda) datacube and
slice it, then reach for cube tools (QFITSView, DPUSER). **Hora et al. do not build
a cube.** Their method — and this skill — works per-exposure:

1. **Slice** each L2 exposure into wavelength-range sub-images by testing each
   pixel's *peak-transmission wavelength* against the target range.
2. **Reproject** the slices onto a common target WCS.
3. **Mosaic** by averaging co-located pixels, with sigma-rejection where >=3
   samples exist (kills cosmic rays, satellite tracks, dead pixels).
4. **Combine** mosaics: tau = ln(F_cont / F_line) for absorption, or
   line = F_line_mosaic - interpolated_continuum for emission.

The method does not slice a cube (the DR1 all-sky cube is for quick-look, not tau
maps — see "DR1 upgrade"), so cube tools solve a problem this method does not have.
DPUSER/QFITSView remain useful only as *interactive inspectors of finished mosaics*,
never as a pipeline stage. If the user asks to automate them, explain this and
redirect — it is a genuine methodological correction, not a preference.

## Workflow

Follow these stages in order. Each has a dedicated reference file with the
authoritative details — read the reference before implementing that stage.

### Stage 0 — Scope and honesty check
Confirm the target (an (l,b) box or named dark cloud) and which figure-class is
being reproduced. Set expectations up front:
- **Reproducible fully:** 3-color mosaics (e.g. Hora Fig 6 for LDN 935),
  point-source aperture-photometry tau (Fig 5, Fig 6 point sets), uncorrected line
  and tau map *structure* (Fig 3/4).
- **NOT reproducible from public data:** the *banding-corrected* absolute tau
  values. The correction (§2.1.2, their Table 1) needs the Tolls et al. Ices
  SPHEREx simulator, which is not public. Say so, produce the uncorrected map, and
  flag residual banding. See `references/banding.md`.

Recommend starting with **LDN 935 (Fig 6)** as the first target: 3-color mosaic +
point-source tau needs no banding correction and no simulator dependency — the
clean first win. Do Fig 4-class extended tau maps second, uncorrected.

### Stage 1 — Discover and retrieve L2 images
Query IRSA for DR1 L2 spectral images (`spherex_dr1`) overlapping the target box,
via astroquery `Irsa.query_sia` / SIA2. (QR2 is no longer served.) Prefer S3 byte-range cutouts over full-frame downloads. This is the
same discovery front-end SPIFF uses. See `references/retrieval.md`.

### Stage 2 — Per-frame WCS handling and reprojection
SPHEREx L2 frames must be reprojected per-frame onto the common grid — naive
stacking is wrong. There is a known ~180-degree rotation plus shear between detector
frames; the WCS in each MEF handles it correctly *only if you reproject each frame
independently* rather than assuming a shared pixel grid. Never trust naive axis or
index order in SPHEREx products — reconstruct axes from header WCS. The same class
of hazard exists in the PSF calibration cube (x-fast vs y-fast plane ordering); see
`references/frame_ordering.md` and the extracted reference
`references/spiff_psf_selection_reference.py`.

### Stage 3 — Wavelength slicing
Each L2 pixel has a peak-transmission wavelength set by its position on the LVF.
For each defined wavelength range, include a pixel in that slice iff its peak
wavelength falls in range. Record the actual per-pixel center wavelength — it is
needed for banding assessment and accurate spectral placement.
See `references/wavelength_ranges.md` for the exact ranges Hora uses per feature
and the narrower DR1 ranges,
and `assets/spherex_bins.csv` for the 102-channel grid.

### Stage 4 — Masking (the two-mask principle)
**This is the stage most often done wrong.** L2 files carry a per-pixel bit-flag
plane (HDU[2]). Build *two different masks* from it, because a pixel is a
contaminant or signal depending on which quantity you estimate:
- **Fit / signal mask** — detector-untrustworthy bits only (SUR_ERROR, NONFUNC,
  MISSING_DATA, HOT, COLD, NONLINEAR, PERSIST). Keeps real source flux.
- **Background mask** — the above PLUS SOURCE, OUTLIER, OVERFLOW, TRANSIENT.
  Removes real source flux and CR outliers, so the background median is not pulled
  up (which would cause over-subtraction).

Background is a median over unmasked pixels in a local box (SPIFF uses 15 px).
**Include the over-mask fallback:** in crowded/extended nebular fields (exactly the
LDN 896 / 935 regime) the official masks can remove *every* clean background pixel;
when that happens, disable masking for the background estimate and retry rather than
returning NaN. See `references/masking.md` for the exact bit definitions and the
IRSA-Helpdesk-recommended bit sets.

### Stage 5 — Mosaic and combine into feature maps
Average reprojected slices per pixel; sigma-reject where >=3 samples. Then:
- **Ice absorption / optical depth:** estimate continuum at the line center by
  linear interpolation between flanking continuum mosaics, then
  tau = ln(F_continuum / F_line). Note the foreground-contamination ceiling: where
  the background through the cloud drops below the detection limit, measured tau
  saturates and *underestimates* true tau regardless of actual column — this is
  physics of the measurement, state it (see `references/tau_maps.md`).
- **Emission (PAH, Bra, H2):** subtract the interpolated continuum from the line
  mosaic. Apply banding caveat.

### Stage 6 — Aperture photometry for point sources / extended regions (optional)
For spectra of specific sources or extended regions (Hora Fig 5, Fig 6 point sets,
Fig 11/13 spectra), use aperture photometry on the reprojected slices with a
*user-selected local background region* (not an annulus — fields are too crowded).
Drop any spectral point whose aperture contains a bad-flagged pixel. Record the
per-slice center wavelength for each point. See `references/aperture_photometry.md`.

## Guardrails (do not violate)

- **MWVO does not recalibrate reference data.** Use the SSDC L2 calibration as
  delivered; reliability of the calibration is delegated to IRSA/SSDC. This skill
  reproduces a *derived* product, it does not re-derive the pipeline.
- **Report uncorrected tau as uncorrected.** Never present banding-corrected values
  unless the simulator correction was actually applied. Underestimated tau from
  unresolved narrow lines (CO2, CO) must be flagged.
- **Galactic (l,b) as the working frame** for ISM targets, consistent with MWVO
  convention, while retaining the native image WCS for reprojection math.
- **State coverage honestly.** QR fields were largely single-coverage; DR1 has
  two passes but coverage is still uneven. Always ship the coverage map; gaps and
  artifacts are shown, not interpolated away.
- **One data release per mosaic.** Never mix DR1 and QR frames.
- **Cite the method.** Attribute the approach to Hora et al. (2026), arXiv:2603.12390,
  and the pipeline to Akeson et al. (2025), arXiv:2511.15823.

## Reference files
- `references/dr1_changes.md` — DR1 vs QR2: what changed, confidence tags, verification
- `references/retrieval.md` — IRSA L2 discovery + cutout retrieval (DR1 collections)
- `references/frame_ordering.md` — per-frame reprojection + axis-ordering hazards
- `references/wavelength_ranges.md` — Hora feature/continuum wavelength ranges
- `references/masking.md` — bit-flag definitions, two-mask sets, fallback
- `references/tau_maps.md` — optical-depth construction + saturation ceiling
- `references/banding.md` — banding artifact, why it happens, correction limits
- `references/aperture_photometry.md` — extended/point-source spectra
- `references/spiff_psf_selection_reference.py` — extracted authoritative PSF-plane
  selection (x-fast reconstruction), as a frame-ordering exemplar
- `assets/spherex_bins.csv` — 102-channel bin centers and widths
- `scripts/spherex_linemap.py` — end-to-end driver (DR1 discovery wired; edit per target)
- Implementation in the MWVO pipeline: `uranodyne/pipeline/irsa.py`
