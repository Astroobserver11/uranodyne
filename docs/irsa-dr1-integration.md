# IRSA DR1 Integration — SPHEREx DR1 and Euclid DR1

*Design note, Session 3 (2026-11-22); live-verified 2026-11-28 (§0). Module: `pipeline/irsa.py` (Acquire stratum).*

> FITA answers *"what did the instrument record?"* — this note records what we
> know about **how IRSA serves the record**, and how sure we are of each fact.

---

## 0. Live verification — 2026-11-28 (cloud session, Rho Oph)

Run against IRSA directly (dispatch steps 3–6). **All service facts below are now confirmed live**;
only the end-to-end run inside ATOP's conda env remains.

| Check | Result |
|---|---|
| SPHEREx collections | `spherex_dr1`, `spherex_dr1_cal`, `spherex_dr1_cube`, `spherex_dr1_deep`, `spherex_qr3`, `spherex_qr3_deep`. **`spherex_qr2` is no longer listed.** |
| DR1 L2 over Rho Oph (r = 30′) | 515 frames, all 6 detectors (D1–D6); pipeline `l2b-v27`, ~63 MB/frame |
| Cutout syntax `?center=ra,dec&size=deg` | Works for L2 (10′ cutout ≈ 4 MB) |
| L2 EXTNAMEs | `IMAGE` (MJy/sr), `FLAGS` (int32), `VARIANCE`, `ZODI`, **`EPSF`** (binary table — not `PSF`), `WCS-WAVE` |
| Spectral WCS `key='W'` | Works: `WAVE-TAB`, axis 1 = Wavelength, axis 2 = **Bandwidth** (µm). **SIP must be disabled** (`wcs.sip = None`); left on it shifts λ by ~0.007 µm (~20% of a channel) |
| Flag bits | Declared in-file as `MSKNnnnn`/`MSKDnnnn`. All 14 QR bits unchanged; **DR1 adds** 20 CROSSTALK, 22 GHOST, 23 GHOST_FPA, 24 GHOST_EXT, 25 STREAK, 26 BLOOM, 27 SNOWBALL, 28 HALO |
| Flag fractions (Rho Oph cutouts) | **SOURCE on 100% of pixels**; HALO 10–14%; TRANSIENT 4–6% → tiered background fallback added |
| All-sky cube | HiPS order-5 tiles (`hips5_cube/.../NpixNNNNN_cube.fits`), 512×512 px, **12.88″/px**, `RA---HPX`/`DEC--HPX` + `WAVE-TAB`, 102 ch 0.753–4.988 µm, ~321 MB/tile; extensions IMAGE, NHITS, FLAGS, SPECTRAL_CHANNELS, WCS-WAVE; `BLANKCH='D3:17,D4:01'` (all-NaN planes). Rho Oph lies in tile NPIX 10745 |
| Cube cutouts | **Not supported** (HTTP 422 "lacks WCS data" — HPX). Read planes remotely with fsspec byte ranges (~9 s/plane): `irsa.cube_planes_remote` |
| Euclid DR1 in SIA2 | **Yes**: `euclid_dr1_wide_DpdMerBksMosaic`, `euclid_dr1_deep_DpdMerBksMosaic`, `euclid_dr1_DpdNirStackedFrame`, `euclid_dr1_DpdVisStackedFrame` |
| Euclid S3 | Anonymous `ls` of `nasa-irsa-euclid-dr1/dr1/` works: MER, MER_SEG, MOC, NIR, RAW, SIR_COMBINED_SPECTRA, SIR_SCIENCE_FRAME, VIS, VIS_QUAD, … |

Code fixes from this check: SIP disabled for the spectral WCS; per-pixel bandwidth map; DR1 artifact bits
(masked for fit and background by default); `flag_bits_from_header` cross-checks every file; tiered background
fallback; no retries on HTTP 4xx; cube read via remote planes. 18 offline tests pass.

---

## 1. Why this matters to MWVO

| Release | Fit to MWVO | Main use |
|---|---|---|
| **SPHEREx DR1** (two full-sky passes, reprocessed L2 + new all-sky cube) | **High** — covers the Galactic plane, 0.75–5 µm, 102 channels | Ice (H₂O 3.05, CO₂ 4.27, CO 4.67 µm) and PAH 3.28 µm maps of Rho Oph; spectral blink frames between 2MASS K and WISE W2; wide-field cube for IWW/WWA context images |
| **Euclid DR1: Foundation** | **Low for IrenBLink** — the wide survey deliberately avoids the Galactic plane | Extragalactic skills (interacting galaxies, photo-z audit); high-latitude cirrus |

SPHEREx native pixels are ~6.2″, so it suits the 0.66°–12° scales (IrenBLink
wide end, IWW) far better than arcminute-scale blink fields.

---

## 2. Confidence key

§3–§4 were written before the live check; where they differ, **§0 wins**. Every fact below carries one of:

- **[S]** — confirmed from IRSA pages surfaced by web search on 2026-11-20
  (summarised, not read in full: direct page fetches were blocked in the cloud
  session that wrote this note).
- **[P]** — from prior knowledge of the SPHEREx Quick Release (QR) products and
  the IRSA tutorials; very likely unchanged for DR1 but **not re-verified**.
- **[?]** — unknown / must be confirmed on ATOP before relying on it.

`pipeline/irsa.py` exposes these as the `VERIFICATION` dict so code and doc agree.

---

## 3. SPHEREx DR1

### 3.1 Contents
- Reprocessed Level-2 spectral images (all survey data to date) **[S]**
- All-sky spectral cube, full sky in the **102 nominal channels** **[S]**
- Earlier Quick Releases remain queryable (e.g. `spherex_qr3`) **[S]**
- Whether DR1 also ships source catalogues / spectra: **[?]**

### 3.2 Access routes **[S]**
astroquery `Irsa` module, IVOA SIA2, browsable directories, and AWS cloud.

| What | SIA2 collection | Status |
|---|---|---|
| L2 spectral images, DR1 | `spherex_dr1` | **[S]** |
| All-sky cube, DR1 | `spherex_dr1_cube` | **[S]** |
| L2 quick release 3 | `spherex_qr3` | **[S]** |
| L2 quick release 2 (Hora et al. 2026 input) | `spherex_qr2` | **[P]** |

Canonical query (from the IRSA *Introduction to SPHEREx Spectral Images* notebook) **[S]**:

```python
from astroquery.ipac.irsa import Irsa
results = Irsa.query_sia(pos=(coord, search_radius),
                         collection=['spherex_dr1', 'spherex_qr3'])
```

Run `Irsa.list_collections(filter='spherex')` on ATOP to confirm the exact list —
`irsa.list_collections()` does this.

### 3.3 Level-2 image layout **[P]**

| EXTNAME | Content | Unit |
|---|---|---|
| `IMAGE` | calibrated surface brightness | MJy/sr |
| `FLAGS` | uint32 bit-mask per pixel | — |
| `VARIANCE` | per-pixel variance | (MJy/sr)² |
| `ZODI` | predicted zodiacal light (subtract before continuum work) | MJy/sr |
| `PSF` | PSF cube (x-fast plane ordering hazard) | — |
| `WCS-WAVE` | lookup table for the spectral WCS | µm |

- 2040×2040 px per detector, 6 detectors, linear variable filters (LVF): each
  pixel's central wavelength depends on its position. **[P]**
- Per-pixel wavelength: alternate WCS `key='W'` using the `-TAB` lookup in
  `WCS-WAVE` → `WCS(hdr, fobj=hdul, key='W')`. **[P]** Code falls back to `None`
  and warns if this fails, rather than guessing.
- Flag bits (Explanatory Supplement / SPIFF; IRSA-Helpdesk-recommended sets) **[P]**:
  `TRANSIENT=0 OVERFLOW=1 SUR_ERROR=2 NONFUNC=6 DICHROIC=7 MISSING_DATA=9 HOT=10
  COLD=11 FULLSAMPLE=12 PHANMISS=14 NONLINEAR=15 PERSIST=17 OUTLIER=19 SOURCE=21`.
  **Re-check against the DR1 supplement** — reprocessing may add bits.

### 3.4 Cutouts **[P]**
IRSA serves on-the-fly cutouts by appending query parameters to an image
access URL: `?center=<ra>,<dec>&size=<deg>`. This avoids downloading ~70 MB
frames. Template is configurable (`irsa.spherex.cutout_template` in `config.yaml`)
in case the DR1 syntax differs.

### 3.5 All-sky cube **[S]/[?]**
- 102 channels, full sky **[S]**.
- Tiling, pixel scale, projection, spectral-axis encoding: **[?]**. `irsa.py`
  reads the cube generically through its FITS WCS (spectral axis via
  `WCS.spectral`) and refuses to guess if no spectral axis is found.
- **Methodological caveat:** a regularised cube co-adds LVF pixels whose
  response curves are centred at different wavelengths. It is ideal for quick
  look, context images and blink frames, but **ice τ maps should still use the
  per-exposure method** (see the updated `spherex-ice-mapping` skill) unless the
  DR1 cube documentation shows the per-channel response is controlled.

### 3.6 What changed vs QR2 for the ice-mapping method
1. **Two full-sky passes** → most fields have ≥2 coverages, many ≥3. Narrower
   wavelength ranges near each feature peak become usable, which is exactly what
   Hora et al. say makes banding "largely vanish". Sigma-rejection (needs ≥3
   samples) now applies over much of the sky.
2. **Reprocessed calibration** — DR1 values supersede QR values; do not mix QR
   and DR1 frames in one mosaic.
3. **New quick-look path** — the all-sky cube.

---

## 4. Euclid DR1: Foundation

| Fact | Status |
|---|---|
| Hosted **entirely in AWS cloud storage** by IRSA | **[S]** |
| Bucket `nasa-irsa-euclid-dr1`, products under prefix `dr1/` | **[S]** |
| Top-level folders include `RAW`, `SIR_COMBINED_SPECTRA`, `VIS`, `catalogs` | **[S]** |
| Anonymous browse with `s3fs` + `Irsa` (IRSA *Euclid DR1: Cloud Access* notebook) | **[S]** |
| Euclid Data Explorer / SIA / TAP serving DR1 | **[?]** — an IRSA docs PR dated 2026-10-28 said not yet; the public announcement (2026-11) implies yes. Check on ATOP. |
| Q1 bucket for comparison: `nasa-irsa-euclid-q1` | **[S]** |
| SIA collection names for DR1 MER mosaics | **[?]** — use `irsa.list_collections('euclid')` |

Coverage: the Euclid Wide Survey avoids low Galactic latitude and the ecliptic.
`irsa.py` warns when a target has |b| < 20°. Rho Oph (b ≈ +16.9°) is outside
Euclid's footprint.

---

## 5. Module design — `pipeline/irsa.py`

```
discover_spherex(ra, dec, radius) ─► SIA2 table (spherex_dr1)
        │ access_url
        ▼
spherex_cutout_url ─► download_cached (retries, pathlib cache)
        ▼
read_spherex_l2 ─► SpherexL2Frame(image − zodi, variance, flags, wcs, λ map)
        ▼
make_masks (two-mask rule) · slice_frame_by_wavelength
        ▼
build_feature_mosaic (per-frame reproject → σ-clipped mean)
        ▼
feature_map ─► τ (absorption) or continuum-subtracted emission, flagged UNCORRECTED

discover_spherex_cube / read_spherex_cube ─► (cube, λ axis, wcs) · cube_channel
euclid_ls / euclid_open ─► anonymous S3 access to nasa-irsa-euclid-dr1
```

Rules honoured: config from `config.yaml` (`irsa:` block), `pathlib`, `logging`,
type hints, docstrings, FITS writes `overwrite=True`, no recalibration of
IRSA/SSDC data, fita imported only lazily (one-way dependency).

---

## 6. Verification checklist for ATOP (one command at a time)

1. `python -c "from astroquery.ipac.irsa import Irsa; print(Irsa.list_collections(filter='spherex'))"`
2. `python -m uranodyne.pipeline.irsa discover` — expect a table of DR1 L2 frames over Rho Oph.
3. `python -m uranodyne.pipeline.irsa fetch --max-frames 2` — then open one in DS9; confirm EXTNAMEs and that `wavelength` is not `None` in the log.
4. Compare flag bits in the DR1 Explanatory Supplement with `FLAG_BITS`.
5. `python -m uranodyne.pipeline.irsa cube` — confirm the cube's spectral axis.
6. `python -c "from astroquery.ipac.irsa import Irsa; print(Irsa.list_collections(filter='euclid'))"`
7. Update `VERIFICATION` in `irsa.py` and the confidence tags here.

## 7. Sources
- [SPHEREx DR1 Overview — IRSA](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html)
- [SPHEREx Data Access — SPHEREx Archive at IRSA](https://caltech-ipac.github.io/spherex-archive-documentation/spherex-data-access/)
- [Introduction to SPHEREx Spectral Images — IRSA Notebooks](https://caltech-ipac.github.io/irsa-tutorials/spherex-intro/)
- [Understanding and Analyzing SPHEREx Mosaic Cubes — IRSA Notebooks](https://caltech-ipac.github.io/irsa-tutorials/spherex-mosaic/)
- [Euclid DR1: Cloud Access — IRSA Notebooks](https://caltech-ipac.github.io/irsa-tutorials/euclid-cloud-access/)
- [IRSA — Euclid](https://irsa.ipac.caltech.edu/Missions/euclid.html)
- [Euclid archive docs PR #14 (DR1 status, 2026-10-28)](https://github.com/Caltech-IPAC/euclid-archive-documentation/pull/14)
- [COSMOS Euclid DR1 Data Access — ESA](https://www.cosmos.esa.int/web/euclid/dr1-data)
- Hora et al. 2026, arXiv:2603.12390 (ice-mapping method); Akeson et al. 2025, arXiv:2511.15823 (pipeline)
