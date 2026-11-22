# SPHEREx DR1 — what changed for ice/PAH mapping

Skill v2, 2026-11-22. Confidence tags:
**[S]** confirmed from IRSA pages via web search (2026-11-20) ·
**[P]** carried over from the Quick Releases, not re-verified for DR1 ·
**[?]** unknown.

## Contents of DR1
- Reprocessed L2 spectral images, all survey data through two full-sky passes **[S]**
- New all-sky spectral cube, 102 nominal channels **[S]**
- QR collections remain queryable (`spherex_qr3` confirmed) **[S]**

## Access
| Product | SIA2 collection | Tag |
|---|---|---|
| L2 images, DR1 | `spherex_dr1` | [S] |
| All-sky cube, DR1 | `spherex_dr1_cube` | [S] |
| L2 QR3 | `spherex_qr3` | [S] |
| L2 QR2 (Hora input) | `spherex_qr2` | [P] |

```python
from astroquery.ipac.irsa import Irsa
results = Irsa.query_sia(pos=(coord, radius), collection='spherex_dr1')   # [S]
```
Routes: astroquery `Irsa`, SIA2, browsable directories, AWS cloud **[S]**.

## L2 file details (all [P] — verify on first DR1 file)
- EXTNAMEs: `IMAGE` (MJy/sr), `FLAGS` (uint32), `VARIANCE`, `ZODI`, `PSF`, `WCS-WAVE`.
- Per-pixel wavelength: `WCS(hdr, fobj=hdul, key='W')` (-TAB lookup in `WCS-WAVE`).
  astropy returns metres for WAVE axes — convert with the WCS's own `cunit`.
- Flag bits: TRANSIENT=0 OVERFLOW=1 SUR_ERROR=2 NONFUNC=6 DICHROIC=7 MISSING_DATA=9
  HOT=10 COLD=11 FULLSAMPLE=12 PHANMISS=14 NONLINEAR=15 PERSIST=17 OUTLIER=19 SOURCE=21.
- Cutouts: `<access_url>?center=<ra>,<dec>&size=<deg>`.

## Method consequences
| Topic | QR2 (Hora) | DR1 |
|---|---|---|
| Coverage | mostly single | >=2 passes almost everywhere |
| Line slice width | wide (avoid gaps) | **narrow, near LVF peak** where coverage allows |
| Banding | strong, uncorrectable publicly | reduced by narrow slices; still **uncorrected** |
| Sigma-rejection (>=3 samples) | rare | common — ship coverage map |
| Mixing releases | — | **never mix DR1 with QR** |
| Cube | none | `spherex_dr1_cube` for quick-look/context only, not tau |

Why not tau from the cube: each cube channel co-adds pixels sampling the feature at
different points of their LVF response curves — the banding mechanism — and the
mixing is no longer visible per pixel. The per-exposure method keeps each pixel's
centre wavelength, which is what banding assessment needs. **[?]** Revisit if the
DR1 cube documentation shows controlled per-channel response.

## 5-minute verification before a live DR1 run
1. `Irsa.list_collections(filter='spherex')` — confirm collection names.
2. Download one DR1 L2 cutout; `fits.info()` — confirm EXTNAMEs.
3. Evaluate `WCS(hdr, fobj=hdul, key='W')` — confirm a sensible 0.75–5 µm map.
4. Compare flag bits with the DR1 Explanatory Supplement.
5. Open one cube cutout — record pixel scale, projection, spectral axis encoding.
Update the [P]/[?] tags here and in `uranodyne/pipeline/irsa.py::VERIFICATION`.

## Sources
- IRSA SPHEREx DR1 Overview: https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html
- SPHEREx Data Access: https://caltech-ipac.github.io/spherex-archive-documentation/spherex-data-access/
- IRSA tutorial, SPHEREx spectral images: https://caltech-ipac.github.io/irsa-tutorials/spherex-intro/
- Hora et al. 2026, arXiv:2603.12390 · Akeson et al. 2025, arXiv:2511.15823
