# CLAUDE.md — UranoDyne / IrenBLink
## Claude Code Project Briefing
### Multi Wave Virtual Observatory (MWVO)

This file is read automatically by Claude Code on every session.
It contains everything needed to work autonomously on this project.

---

## What This Project Is

UranoDyne is a Python-based multi-wavelength astronomy data processing and
visualisation pipeline. Its primary product is **IrenBLink** (Infra-Red Enhanced
Blink Comparison) — a digital blink comparator that retrieves, registers, and
composites data from multiple astronomical surveys to reveal ISM structure,
proper motion, and multi-wavelength astrophysical phenomena along the Galactic plane.

This is an initiative of the **Multi Wave Virtual Observatory (MWVO)**.
Owner: Ignacio (astroobserver88@gmail.com)
Machine: ATOP, Windows 11, IP 192.168.1.236
Conda env: `uranodyne` (Python 3.11)
Repo: https://github.com/Astroobserver11/uranodyne

Related repos:
- MWVO_FITA: https://github.com/Astroobserver11/MWVO_FITA (output format / data product spec)
- cluster-parallax-notes: https://github.com/Astroobserver11/cluster-parallax-notes
- irdc-hh-crossmatch: https://github.com/Astroobserver11/irdc-hh-crossmatch

> FITA answers *"what did the instrument record?"*
> URANODYNE is what produces that answer.

---

## Architecture (v1.0.0 — current)

| Stratum | Modules | What it does |
|---|---|---|
| **Acquire** | `skyview`, `surveys`, `hips`, `local_survey`, `hi4pi`, `edenhofer`, `irsa` | sky position → real bytes on disk |
| **Co-register** | `reproject`, `register`, `blink`, `irenblink` | many bands and epochs → one frame, aligned to sub-pixel |
| **Measure** | `calibration`, `photometry`, `sed_analysis`, `xray_absorption`, `paci` | aligned pixels → physical quantities with uncertainty and anchor class |
| **Emit** | `export`, `plugins/{ds9, samp_ds9, qfitsview}` | viewers, plots, animations, products |

Quick start:
```python
from uranodyne.pipeline import IrenBLink

ib = IrenBLink(ra_deg=299.901, dec_deg=22.721, radius_arcmin=20.0)
ib.fetch(); ib.reproject(); ib.register(); ib.compose()
ib.save("m27.fita")
```

---

## Project Modules (Four-module plan)

| Module | Name           | Status        | Description                                              |
|--------|----------------|---------------|----------------------------------------------------------|
| Ia     | IrenBLink Core | 🟡 In progress | Retrieval → registration → compositing → blink GUI       |
| Ib     | Context Images | 🟡 Designed   | Wide-field multi-λ composites: IWW and WWA               |
| Ic     | Catalogues     | 🔴 Pending    | Source detection, VIZIER cross-ref, VO submission        |
| II     | Publications   | 🔴 Pending    | AGI co-authorship + World Wide Telescope visualisation   |

---

## Repository Structure

```
uranodyne/
├── CLAUDE.md            ← YOU ARE HERE — read this first every session
├── JOURNAL.md           ← Project journal — append an entry each session
├── README.md            ← User-facing overview (full architecture)
├── pyproject.toml       ← Package metadata and dependencies
├── config.yaml          ← Target coordinates, survey params, paths (Rho Oph pilot)
├── setup.bat            ← Windows Anaconda Prompt setup script
│
├── pipeline/            ← Core acquisition + co-registration modules
│   ├── irenblink.py     ← IrenBLink class (main entry point)
│   ├── skyview.py       ← NASA SkyView retrieval
│   ├── surveys.py       ← Survey band definitions
│   ├── hips.py          ← HiPS tile retrieval
│   ├── local_survey.py  ← Local FITS archive integration
│   ├── hi4pi.py         ← HI4PI 21cm survey
│   ├── edenhofer.py     ← Edenhofer 2023 dust distances
│   ├── irsa.py          ← SPHEREx DR1 / Euclid DR1 retrieval + ice/PAH maps
│   ├── reproject.py     ← WCS grid reprojection
│   ├── register.py      ← Sub-pixel registration (astroalign + reproject)
│   └── blink.py         ← Blink comparator logic
│
├── calibration.py       ← Photometric calibration and uncertainty
├── photometry.py        ← Source detection (photutils/sep) + aperture phot
├── sed_analysis.py      ← SED fitting and trust classification
├── xray_absorption.py   ← X-ray column density / absorption
├── paci.py              ← PACI anchor class assignment
├── export.py            ← FITA export + product emission
├── cli.py               ← Command-line interface
│
├── plugins/             ← External viewer integrations
│   ├── ds9.py           ← DS9 XPA bridge
│   ├── samp_ds9.py      ← SAMP → DS9 bridge
│   └── qfitsview.py     ← QFitsView subprocess launch
│
├── instrument_db/       ← Instrument response / bandpass definitions
│   └── instruments.json
│
└── docs/
    ├── context-images.md   ← IWW/WWA taxonomy and production recipe
    └── uranodyne-overview.md ← Original MWVO project description
```

---

## Development Environment

**OS:** Windows 11
**Shell:** Anaconda Prompt (use this, not PowerShell, for conda commands)
**Conda env:** `uranodyne` — always activate before running anything:
```
conda activate uranodyne
```
**Python:** 3.11
**Working directory:** C:\Users\astro\uranodyne_repo\  (git clone; editable install)

**Key rule:** One command at a time. Paste output before proceeding to next step.
Ignacio is learning the environment — do not chain commands without confirmation.

---

## Dependencies

Install inside the `uranodyne` conda env (run `setup.bat` for automated setup):
```bash
pip install astropy astroquery pyvo reproject astroalign photutils sep ccdproc \
  scikit-image Pillow matplotlib APLpy pandas prefect h5py anthropic arxiv ads \
  python-docx requests fitsio numpy scipy pywwt pyregion PyQt5 umap-learn
```

External binaries (install separately):
- **DS9** — https://ds9.si.edu/site/Download.html
- **QFitsView** — https://www.mpe.mpg.de/~ott/QFitsView/
- **astrometry.net** — system package (choco install or WSL apt)
- **pyds9** — requires XPA library, Windows build is manual (defer until DS9 confirmed working)

---

## Pilot Field

**Target:** Rho Ophiuchi
**RA:** 246.48° (J2000)
**Dec:** −24.38° (J2000)
**Field:** 60 arcminutes (IrenBLink); 12° IWW; 29° WWA

This is set in `config.yaml`. Do not change it without Ignacio's instruction.

---

## Survey → IrenBLink Product Map

| Product   | R channel       | G channel           | B channel       | Alpha      |
|-----------|-----------------|---------------------|-----------------|------------|
| RaB+α     | avg(DSS1R,DSS2R)| avg(all 4 DSS)      | avg(DSS1B,DSS2B)| 2MASS J    |
| WISE-S+α  | WISE W2 (4.6μm) | avg(W1,W2)          | WISE W1 (3.4μm) | 2MASS J    |
| WISE-L+α  | WISE W4 (22μm)  | avg(W3,W4)          | WISE W3 (12μm)  | 2MASS J    |
| JHK+α     | 2MASS J         | 2MASS H             | 2MASS K         | 2MASS J    |

All products saved as: FITS MEF (multi-extension) + PNG (8-bit RGBA) in output/

---

## Context Images — IWW and WWA (Module Ib)

See `docs/context-images.md` for full recipe. Summary:

**IWW (In-With-What):** 1.5°–12°, DSS2 base, WISE where retrievable
- At 12°: prefer WWA recipe (Mellinger + Planck 857 + IRIS + ROSAT) to avoid WISE chunking
- At 3°: DSS2 + WISE W1/W2 + W3/W4; W1/W2 lose point-source efficacy near the plane at 900px
- WISE retrieval strategy: 4×4 mosaic at 3° tiles (16 tiles) NOT 3×3 at 4° tiles

**WWA (Where-With-All / LCI):** 20°–40°, typically 29°
- Stack: Mellinger + Planck 857 Subtract + IRIS + Hα + ROSAT
- SkyView serves Mellinger at native resolution up to 29°

**Atlas scale ladder:** 29°–40° WWA → 3°–12° IWW → 0.125°–3° IrenBLink (0.66° typical)

---

## Blink GUI — Cognitive Manifold Dynamics (CMD)

The IrenBLink GUI implements **Cognitive Manifold Dynamics** — intelligent traversal
of the multi-wavelength data manifold to guide the astronomer's eye.

### CMD Features (implement in this order)

**1. Adaptive blink rate** [NEXT TO IMPLEMENT]
- Compute per-pixel RMS difference between each consecutive frame pair
- Map difference magnitude → blink interval (high diff = slow, low diff = fast)
- Add `auto_rate` toggle button to GUI; slider becomes "max rate" in auto mode

**2. Difference overlay heat map** [NEXT TO IMPLEMENT]
- On each frame transition, compute abs(frame_A - frame_B)
- Render as semi-transparent hot colormap overlay on top of displayed frame
- Add `show_diff` toggle button and opacity slider

**3. Manifold-ordered frame sequencing**
- Compute pairwise frame distances (normalised cross-correlation or histogram chi²)
- Solve approximate TSP to find most-informative blink path

**4. UMAP navigator panel**
- Flatten each frame to 1D feature vector (downsampled + histogram bins)
- Run UMAP to 2D, display scatter in side panel
- Click-drag to define blink path through the 2D manifold

---

## External Tool Integration

### DS9
- Interface: XPA protocol via `pyds9` → `plugins/ds9.py`
- DS9 must be running before pyds9 can connect
- SAMP fallback: `astropy.samp.SAMPIntegratedClient`

### QFitsView
- Interface: subprocess launch via `plugins/qfitsview.py`

### World Wide Telescope
- Interface: `pywwt` (Jupyter widget + standalone)
- Target: feed IrenBLink composite PNGs as WWT image layers

### Aladin / SIMBAD
- Interface: SAMP protocol via `astropy.samp`
- SAMPHubServer must be started first (C:\Users\astro\samp_hub.py)
- Startup order: SAMPHubServer → DS9 (File→SAMP→Connect) → SAMPIntegratedClient

### FITA
- UranoDyne imports from the `fita` package — do NOT make fita depend on uranodyne
- Install fita separately from its repo before using uranodyne

---

## NAS Storage

- **Device:** Western Digital My Cloud
- **Local IP:** 192.168.1.169
- **Cloud:** os5.mycloud.com/cloud/shares
- **Relevant shares:** astroobserver (most recent, Sep 2025), uranoiash
- **Use for:** archiving processed output/ FITS products and catalogues

---

## Current Blockers

1. ~~**conda env setup on ATOP**~~ — RESOLVED 2026-11-28: base env healthy;
   `conda create -n uranodyne python=3.11` succeeded (Python 3.11.15).

2. **pyds9 on Windows** — requires manual XPA build. Defer until DS9 confirmed working.

3. **astrometry.net on Windows** — best via WSL or chocolatey. Defer until needed.

4. ~~**fita package**~~ — RESOLVED 2026-11-28: `pip install -e C:\Users\astro\MWVO_FITA`
   (mwvo-fita 1.5.0), then `pip install -e ".[irsa,pipeline,dev]"` in uranodyne_repo.

---

## What To Work On Next (priority order)

1. ~~Verify conda `uranodyne` env~~ — done 2026-11-28
2. ~~Install fita package from MWVO_FITA repo~~ — done 2026-11-28
3. Run `python -m uranodyne.cli` on Rho Ophiuchi and confirm FITS files land in `data/`
4. Verify sub-pixel registration to 2MASS J
5. Verify 4 IrenBLink composite products in `output/`
6. Verify blink GUI: frame loading + blink works
7. Implement CMD feature 1: adaptive blink rate in `pipeline/blink.py`
8. Implement CMD feature 2: difference overlay in `pipeline/blink.py`
9. Write `pipeline/catalogue.py` (Phase Ic)
10. ~~Verify `pipeline/irsa.py` on ATOP~~ — done 2026-11-28 (tests, discover, fetch, cube);
    next: build Rho Oph SPHEREx DR1 H₂O / CO₂ / PAH maps

---

## Journal Protocol

After every Claude Code session, append an entry to JOURNAL.md:

```markdown
### SESSION N — YYYY-MM-DD
#### Accomplished
- ...
#### Issues encountered
- ...
#### Pending
- ...
```

---

## Key Scientific Context

- **RaB+α purpose:** DSS spans ~50 years of epochs. Blinking DSS1 vs DSS2 in
  optical reveals proper motion of nearby red dwarfs, high-velocity stars, and
  potentially brown dwarfs — objects that shift visibly while background stays fixed.

- **WISE purpose:** W3/W4 penetrate cold dust the DSS cannot see. WISE-L composite
  reveals embedded HII regions, warm dust shells, star formation. Blinking WISE
  against DSS shows where cold dust becomes transparent.

- **2MASS purpose:** Astrometric registration anchor + fills WISE overexposed regions
  (hottest ISM activity). Near-IR JHK composite traces stellar population at depth.

- **ISM focus:** Primary science target is the Galactic plane volume — interstellar
  medium dynamics, dust structure, HII region boundaries, energetic events.

- **GAIA DR3:** Proper motion standard. Cross-reference detections to confirm
  or extend GAIA catalogue especially for faint moving objects.

- **FITA format:** The UranoDyne output format — a calibrated, co-registered,
  provenance-stamped multi-wavelength cube carrying physical quantities with
  error bars and trust class.

---

## Coding Standards

- Python 3.11, type hints throughout
- All functions have docstrings
- Use `pathlib.Path` not string paths
- Use `logging` not `print` for pipeline output
- Config always loaded from `config.yaml` — no hardcoded coordinates
- FITS output always uses `overwrite=True`
- Test each module can be run standalone: `python -m uranodyne.cli`
- Line length: 100 chars (ruff configured in pyproject.toml)
- Never make fita depend on uranodyne (one-way dependency only)

---

*CLAUDE.md maintained by Claude (Sonnet 4.6) in collaboration with Ignacio / MWVO*
*Place this file in the root of the UranoDyne repo before opening with Claude Code*
*Last updated: 2026-11-22 — Session 3 SPHEREx/Euclid DR1 integration + skill v2*
