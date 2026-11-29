# UranoDyne Project Journal
### Multi Wave Virtual Observatory (MWVO)
**Maintained by:** Ignacio — astroobserver88@gmail.com
**Machine:** ATOP · Windows 11 · Miniconda3 · conda env: uranodyne
**Repo:** https://github.com/Astroobserver11/uranodyne
**Started:** 2026-07-08

---

## Mission Statement

UranoDyne is the software initiative of the Multi Wave Virtual Observatory (MWVO).
Its primary instrument is IrenBLink — an Infra-Red Enhanced Blink Comparison
environment — designed to retrieve, calibrate, register, and composite
multi-wavelength astronomical survey data into science-ready data products
for the study of the interstellar medium along the Galactic plane volume.

UranoDyne seeks to re-naturalise astrophysical information and present it as
an aid to human sense perception. Its products complement ESA Aladin, SIMBAD,
VizieR, DS9, QFitsView, AstroImageJ, and World Wide Telescope.

UranoDyne turns a position on the sky into a calibrated, co-registered,
provenance-stamped multi-wavelength FITA cube — and then turns that cube into
physical quantities carrying error bars and a trust class.

---

## Module Status

| Module | Name           | Description                                          | Status         |
|--------|----------------|------------------------------------------------------|----------------|
| Ia     | IrenBLink Core | Retrieval, registration, compositing, blink GUI      | 🟡 In progress |
| Ib     | Context Images | IWW / WWA wide-field multi-λ composites              | 🟡 Designed    |
| Ic     | Catalogues     | Source detection, VIZIER cross-ref, VO submission    | 🔴 Pending     |
| II     | Publications   | AGI co-authorship, World Wide Telescope visualisation| 🔴 Pending     |

---

## Session Journal

---

### SESSION 1 — 2026-07-08

#### Accomplished

**1. Project architecture defined**

Full four-module UranoDyne architecture designed and documented.
Survey data sources mapped: DSS1/2 (5 plates, multi-epoch), 2MASS JHK
(astrometric reference), WISE W1–W4 (IR), PanSTARRS grizy, GAIA DR3
(proper motion standard), NASA SkyView (all-sky, Module Ib),
VizieR TAP (catalogue cross-reference, Module Ic).

IrenBLink data products defined:
- RaB+α     DSS (Red avg Blue) + alpha      ISM proper motion, cold dark dust
- WISE-S    (W2, avg, W1) + alpha           stellar continuum, warm dust
- WISE-L    (W4, avg, W3) + alpha           hot dust, HII regions
- JHK+α     2MASS (J, H, K) + alpha        near-IR stellar populations

Pilot field designated: Rho Ophiuchi (RA=246.48°, Dec=−24.38°, 60 arcmin)

**2. Python library stack identified — 7 functional categories**

```
Data retrieval:       astroquery, pyvo, requests, astropy.io.votable
FITS I/O:             astropy.io.fits, astropy.wcs, astropy.nddata, fitsio
Image reduction:      ccdproc, numpy, scipy, scikit-image, Pillow
Astrometry:           astroalign, reproject, astropy.coordinates, astrometry.net
Source detection:     photutils, sep, astropy.table, astroquery.gaia
Visualisation:        matplotlib, APLpy, astropy.visualization, PyQt5
Tool integration:     pyds9, pyregion, pywwt, subprocess, astropy.samp
Catalogues/pipeline:  pandas, prefect, pathlib, h5py
Publications/AGI:     anthropic SDK, arxiv, ads, python-docx
```

**3. Google Drive project scaffold created (Session 1)**

Root: UranoDyne (Drive folder ID 1axNmONHYJZI7n76q5I5VJkrGgdjJun7_ — may expire)

Files created on Drive:
- README.md, pyproject.toml, config.yaml
- pipeline/__init__.py, pipeline/retrieve.py, pipeline/register.py, pipeline/composite.py
- gui/blink.py

**4. External tool integration architecture decided**

- DS9: XPA bridge via pyds9 — peer process, pipeline sends frames
- QFitsView: subprocess launch from blink GUI
- World Wide Telescope: pywwt (Jupyter widget + standalone)
- Aladin: SAMP protocol via astropy.samp
- astrometry.net: system binary called via subprocess for blind plate solving

**5. Cognitive Manifold Dynamics adopted as blink GUI design principle**

The IrenBLink blink comparator implements CMD as intelligent traversal of the
multi-wavelength data manifold. Four CMD features planned for blink.py:

  a) Adaptive blink rate — high-diff pairs → slow blink; low-diff → fast
  b) Difference overlay heat map — abs(A−B) as semi-transparent overlay
  c) Manifold-ordered frame sequencing — approximate TSP on distance matrix
  d) UMAP navigator panel — 2D projection; click-drag to define blink path

Implementation priority: (b) adaptive rate + (c) overlay first, then (a), then (d).

**6. Windows / Anaconda environment — setup initiated, issue encountered**

Target: conda env `uranodyne`, Python 3.11, ATOP machine (192.168.1.236).

Issue: conda base environment corrupted mid-session.
Cause: user typed `conda activate uranodyne` at `Proceed ([y]/n)?` prompt,
causing mid-transaction abort corrupting:
  C:\Users\astro\miniconda3\conda-meta\botocore-1.43.0-pyhd8ed1ab_0.json

Resolution steps issued:
  1. conda install --revision 0
  2. conda clean --all
  3. del corrupted JSON, conda install botocore
  4. conda create -n uranodyne python=3.11
  5. conda activate uranodyne   ← on its own line, after transaction completes

Status: PENDING — awaiting user confirmation that environment is healthy.

#### Issues encountered

- pip install in cloud container failed (sandbox has no PyPI access); user runs on ATOP
- conda base env corruption (mid-transaction interrupt) — fix issued, unconfirmed
- Google Drive folder ID expired mid-session; CLAUDE.md and JOURNAL.md uploaded to
  Drive root instead of UranoDyne/ subfolder; user should drag them in manually

#### Pending

- Confirm conda base env repaired on ATOP
- First live pipeline run: retrieve → register → composite on Rho Ophiuchi
- Implement CMD adaptive blink rate
- Implement CMD difference overlay heat map

---

### SESSION 2 — 2026-10-28

#### Accomplished

**1. Context image taxonomy designed and documented (Module Ib)**

Full IWW/WWA taxonomy developed and stored in memory and docs/context-images.md.

*IWW — In-With-What:* 1.5°–12° field; DSS2 base; WISE where retrievable.
- At 12°: prefer WWA recipe (Mellinger + Planck 857 + IRIS + ROSAT) to avoid WISE chunking
- At 3°: DSS2 + WISE; but W1/W2 lose point-source display efficacy at 900px in-plane
- WISE SkyView strategy: 4×4 mosaic at 3° tiles (16 tiles), NOT 3×3 at 4° tiles

*WWA — Where-With-All (LCI / Large Context Image):* 20°–40°, typically 29°
- Stack: Mellinger (base) + Planck 857 GHz Subtract (synthetic density) +
  IRIS short/long Screen + Hα Screen + ROSAT pushed-Lummask Screen
- SkyView serves Mellinger at native resolution up to 29°

*MWVO vocabulary canonicalized:*
- Lummask: transparency mask built from a channel's own luminosity
- Pushed Lummask: Curves nonlinear transform midpoint (128,128)→(128,190)
- Synthetic density: what Planck 857 Subtract provides to the Mellinger
- IRIS blooms: IRIS point sources composited Screen to replace Mellinger point sources

*Atlas nesting structure:* 29°–40° WWA → 3°–12° IWW → 0.125°–3° IrenBLink (0.66° typical)

**2. SkyView WISE retrieval constraints documented empirically**

- At 3° × 900px: WISE W1/W2 lose point-source display efficacy (especially in-plane)
- 12°: preferred 4×4 at 3° tiles; 3×3 at 4° tiles too heavy for SkyView
- Planck 857 holds purpose well at both 12° and 29°; best cold+warm dust tracer at context scale

**3. Session encapsulated and pushed to GitHub (Astroobserver11/uranodyne)**

Files added in this session:
- CLAUDE.md: updated project briefing for v1.0.0 architecture
- JOURNAL.md: this file
- docs/context-images.md: full IWW/WWA taxonomy, production recipe, SkyView constraints
- docs/uranodyne-overview.md: original MWVO project description (verbatim source)
- config.yaml: Rho Ophiuchi pilot field configuration
- setup.bat: Windows Anaconda Prompt automated environment setup

The repo already contained the full v1.0.0 pipeline (pipeline/irenblink.py,
skyview.py, surveys.py, hips.py, hi4pi.py, edenhofer.py, reproject.py,
register.py, blink.py, calibration.py, photometry.py, sed_analysis.py,
xray_absorption.py, paci.py, export.py, cli.py, plugins/, instrument_db/).

**4. Google Drive updated**

Session knowledge files also uploaded to UranoDyne/ folder on Drive.

#### Issues encountered

- mcp__claude-code-remote__add_repo called with wrong repo name (astroobserver11/astroobserver11)
  — repo found via list_repos as Astroobserver11/uranodyne
- Context summary had different (older) code scaffold than what was in the actual repo

#### Pending

- Confirm conda base env repaired on ATOP (carried from Session 1)
- First live pipeline run using new v1.0.0 IrenBLink class
- Implement CMD adaptive blink rate in pipeline/blink.py
- Implement CMD difference overlay in pipeline/blink.py
- Write pipeline/catalogue.py (Phase Ic)
- Move CLAUDE.md and JOURNAL.md from Google Drive root into UranoDyne/ subfolder
  (uploaded to root due to expired folder ID in Session 1)

---

### SESSION 3 — 2026-11-22
#### Accomplished
- Assessed SPHEREx DR1 and Euclid DR1 (IRSA, Nov 2026) for MWVO: SPHEREx high value
  (ice/PAH maps of Rho Oph, spectral blink frames, IWW/WWA cube); Euclid low for the
  Galactic plane (Rho Oph b≈+17°, outside Euclid Wide).
- Wrote `docs/irsa-dr1-integration.md` (access routes, collections, L2 layout, Euclid S3,
  confidence tags, ATOP verification checklist).
- Added `pipeline/irsa.py` (Acquire): SIA2 discovery (`spherex_dr1`, `spherex_dr1_cube`),
  cached cutouts with retries, L2 reader with per-pixel wavelength, two-mask rule,
  per-frame reprojection, σ-clipped mosaics + coverage, τ/emission maps flagged
  uncorrected, cube reader, Euclid DR1 anonymous-S3 helpers, lazy FITA bridge, CLI.
- Added `tests/test_irsa.py` — 12 offline tests pass (synthetic MEFs).
- `config.yaml`: new `irsa:` block (disabled). `pyproject.toml`: `irsa` extra.
- Upgraded skill `spherex-ice-mapping` to v2 (DR1) under `skills/`, packaged zip.
- Dispatch for ATOP/BTOP/CTOP: `dispatch/DISPATCH-2026-11-22-skills-upgrade.md`.
#### Issues encountered
- Cloud session could not fetch IRSA pages directly (fetch tool DNS-blocked; curl denied
  by permission classifier), so facts come from web-search summaries + QR knowledge;
  unverified items are tagged [P]/[?].
- No live Claude session on ATOP/BTOP/CTOP — dispatch left as a repo file.
#### Pending
- ATOP verification run (dispatch steps 1–6); update `VERIFICATION` tags.
- First Rho Oph DR1 H₂O/CO₂/PAH maps once verified.
- Install skill v2 on all machines.

#### Addendum 2026-11-28 — live IRSA check (PR #1)
- Ran dispatch steps 3–6 against IRSA from the cloud session (ATOP not attached).
- Confirmed: DR1 collections (qr2 gone; dr1_deep/dr1_cal new), 515 L2 frames over
  Rho Oph, cutout syntax, EXTNAMEs (EPSF not PSF), MSKN flag keys, cube = HPX HiPS
  order-5 tiles 12.88″ (no cutouts), Euclid DR1 in SIA2 + S3.
- Fixed: SIP disabled for spectral WCS (was shifting λ ~0.007 µm); bandwidth map;
  DR1 artifact bits masked; per-file flag cross-check; tiered background fallback
  (SOURCE = 100% in Rho Oph); no retries on HTTP 4xx; remote cube plane reads.
- Tests 12 → 18, all pass. Remaining: ATOP conda-env end-to-end run.

#### Addendum 2026-11-28 (later) — ATOP verification complete
- Guided step-by-step on ATOP (Anaconda Prompt). Repo is `C:\Users\astro\uranodyne_repo`
  (CLAUDE.md path corrected). No `uranodyne` env existed; base conda is healthy.
- `conda create -n uranodyne python=3.11` → 3.11.15; `pip install -e MWVO_FITA` (1.5.0);
  `pip install -e ".[irsa,pipeline,dev]"`.
- Results: 18/18 tests; discover 515 DR1 frames; fetch 2 × 8.8 MB cutouts with λ
  1.137–1.293 µm (D2) and 3.866–4.055 µm (D5), ~1.5 % fit-masked; cube planes at
  3.033/3.293/4.257 µm from tile NPIX 10745 (target at x=233, y=138).
- Blockers 1 (conda) and 4 (fita) resolved. Discover table narrowed for the console.

#### Addendum 2026-11-28 (evening) — PR #1 merged; Claude Code plugin
- PR #1 merged into main (bdd85d4).
- New Claude Code plugin `mwvo-spherex` 0.1.0 in `claude-plugins/mwvo-spherex/`: skill
  `spherex-ice-mapping` v2 (moved here — single source) + commands `/spherex-collections`,
  `/spherex-discover`, `/spherex-fetch`, `/spherex-cube`, `/spherex-verify`.
- Repo is now a marketplace (`.claude-plugin/marketplace.json`, name `mwvo`). Validated,
  secret-scanned, and test-installed from a local clone (enabled).
- Pending: merge to main so `/plugin install mwvo-spherex --marketplace
  Astroobserver11/uranodyne` works; install on ATOP/BTOP/CTOP; upload zip to claude.ai.

#### Addendum 2026-11-28 (night) — Rho Oph SPHEREx DR1 CO₂ τ and PAH maps, 120′
- New `pipeline/spherex_maps.py` + `irsa map` CLI: streaming two-pass mosaics, leave-one-out
  clipping, reuse of local frames/cutouts, nothing deleted; products under
  `<survey_root>/<field>/{raw data,process data}`.
- Cloud run (120′ field, Galactic TAN, 6.15″): 445 D4–D6 frames queried, 397 cutouts kept
  (4.6 GB), 48 no-overlap; CO₂ 280 frames, PAH 255 frames (PAH re-run reused 255/288).
- Fixes found by the run: PAH needs D4+D5 (red continuum on the detector edge — first run
  was striped by coverage gaps); CO₂ blue continuum moved off Brα; flag bit 29
  SATELLITE_HALO; 422 "no overlap" not an error; plain mean±σ clipping cannot reject at
  DR1 depths → leave-one-out.
- Striping answer (two-scale correlations, faint 70 %): CO₂ none (|r| ≤ 0.08); PAH follows
  line-band coverage (r ≈ −0.38 at 4′ and 17′), not banding (r ≈ 0) and not partial
  processing (all frames DR1 L2 v27). 72 % of PAH pixels have < 3 samples.
- E: (18 TB) is now on CTOP; production run there into `E:\survey\Rho Ophiuchi\`.
- Next: per-frame offset matching across overlaps to remove PAH coverage stripes.

#### Addendum 2026-11-29 — ATOP production run on E: (18 TB)
- `irsa map --scale 2 --features CO2,PAH --survey-root E:\survey --reuse-dir E:\survey`
  → `E:\survey\Rho Ophiuchi\{raw data,process data}`; 445 frames, downloads 1980 s.
- Results identical to the cloud run: CO₂ 88.1 % filled, median 3 samples, no stripe
  signal; PAH 87.2 %, median 2, stripes follow coverage.
- E:\survey already holds 1172 other SPHEREx L2 files (not DR1 v27 product names, so
  correctly not reused — releases are never mixed). Inventory them before any reuse.

## Pending Work

### Immediate — before first pipeline run

- [ ] Confirm conda base environment repaired on ATOP
- [ ] Install fita package from MWVO_FITA repo
- [ ] Activate uranodyne conda env and run pip install (see setup.bat)
- [ ] Clone uranodyne repo to ATOP
- [ ] First live test: IrenBLink(ra_deg=246.48, dec_deg=-24.38, radius_arcmin=60).fetch()
- [ ] Confirm FITS files appear in data/

### Phase Ia — IrenBLink core

- [ ] Verify sub-pixel alignment to 2MASS J
- [ ] Verify all four composite products
- [ ] Blink GUI: install PyQt5, verify frame loading and blink
- [ ] DS9 integration — install DS9, test XPA send
- [ ] QFitsView — test subprocess launch from blink GUI
- [ ] CMD implementation:
    - [ ] Adaptive blink rate (inter-frame difference metric)
    - [ ] Difference overlay heat map
    - [ ] Manifold-ordered frame sequencing (TSP)
    - [ ] UMAP navigator panel

### Phase Ib — Context images

- [ ] IWW at 12°: Mellinger + Planck 857 + IRIS + ROSAT pipeline
- [ ] IWW at 3°: DSS2 + WISE W1/W2 pipeline
- [ ] WWA at 29°: full stack pipeline
- [ ] First Ib data products for Rho Ophiuchi at all three scales

### Phase Ic — Catalogues

- [ ] pipeline/catalogue.py
    - photutils/sep source detection on registered frames
    - VIZIER TAP cross-reference via pyvo + astropy.io.votable
    - VO-compliant output (VOTable + FITS)
    - Community submission format
- [ ] First Rho Ophiuchi catalogue draft

### Phase II — Publications and AGI

- [ ] publications/agi.py — Anthropic SDK co-author module
- [ ] arxiv + ADS literature retrieval integration
- [ ] pywwt World Wide Telescope visualisation pipeline
- [ ] First MWVO data release paper draft

### Infrastructure

- [ ] pyds9 Windows build (requires XPA library)
- [ ] astrometry.net Windows installation and PATH config
- [ ] Prefect DAG wiring for resume-on-failure
- [ ] NAS output routing — WD My Cloud (192.168.1.169), shares: astroobserver, uranoiash
- [ ] SAMP hub for live Aladin feed

---

## Key Design Decisions

| Decision                  | Choice                        | Rationale                                         |
|---------------------------|-------------------------------|---------------------------------------------------|
| Astrometric reference     | 2MASS J band                  | Best stellar density + astrometric stability      |
| Registration method       | astroalign + reproject        | Star-pattern matching then WCS grid reprojection  |
| Output format             | FITA (via fita package)       | VO-standard, calibrated, provenance-stamped       |
| Default stretch function  | asinh                         | Preserves faint ISM and bright sources together   |
| GUI framework             | PyQt5                         | Native desktop, DS9 XPA compatible                |
| Pipeline orchestration    | Prefect (planned)             | DAG with resume-on-failure for long survey runs   |
| Pilot field               | Rho Ophiuchi                  | Rich ISM, well-studied, all surveys available     |
| Blink design principle    | Cognitive Manifold Dynamics   | Intelligent manifold traversal, not simple flip   |
| Context image taxonomy    | IWW (1.5°–12°) + WWA (20°–40°)| Scale-matched to survey resolution and SkyView    |
| WISE retrieval strategy   | 4×4 at 3° tiles for 12°      | Empirically more reliable than 3×3 at 4°          |

---

*Journal maintained collaboratively by Ignacio (MWVO) and Claude (Sonnet 4.6)*
*Next entry: after ATOP verification of pipeline/irsa.py and first pipeline run*
