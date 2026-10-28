# UranoDyne Context Images
## Module Ib — IWW / WWA Production Reference
### Multi Wave Virtual Observatory (MWVO)

*Documented in collaboration: Ignacio (MWVO) + Claude (Sonnet 4.6), 2026-10-28*

---

## Overview

Context images give an IrenBLink data product its spatial and astrophysical
setting. Two categories exist, distinguished by scale and scientific purpose:

| Category | Full name | Acronym | Field | Base survey | Purpose |
|----------|-----------|---------|-------|-------------|---------|
| In-With-What | Shows target within its immediate environment | IWW | 1.5°–12° | DSS2 | e.g. NGC 1333 inside Perseus MC |
| Where-With-All | Shows where target sits in Galaxy relative to the Galactic plane | WWA / LCI | 20°–40° (typically 29°) | Mellinger | Canonical galactic province — Ophiuchus MC ≠ Orion A ≠ Taurus ≠ Perseus ≠ Cas/Cepheus |

The MWVO Atlas is constructed as a nested scale ladder:

```
29°–40° WWA
    └── 3°–12° IWW (several sub-panels possible)
            └── 0.125°–3° IrenBLink (0.66° typical upper bound for high-res)
```

IrenBLink fields are marked as coloured squares overlaid on the 12° IWW image.

---

## Standard Pixel Widths

Always multiples of 900:
- **1800 px** — economy
- **2700 px** — standard
- **3600 px** — high resolution

---

## WWA / LCI Production Recipe

**Field:** 20°–40°, typically 29° (SkyView serves Mellinger at native resolution up to 29°)
**Reference PSD:** `C:\Users\astro\training two\LCI@ G_T_010,010 layered.psd`
**All flux raster channels:** acquired in log scaling

### Layer Stack (bottom to top)

#### 1. Mellinger (base)

| Sub-layer | Content | Transfer |
|-----------|---------|----------|
| 1a | Mellinger RGB (full) | Normal (base) |
| 1b | Mellinger no-stars: Mellinger RGB cleaned with Dust & Scratches, radius 16, threshold 10 (for 29° × 2700 px) | Normal, above 1a |
| 1c | Isolated Mellinger point sources: (RGB) − (no-stars) = stars only | **Screen** |

*Note: Mellinger corrected for excess blue from atmosphere-filtered ground-based imaging.
Version A = with stars, Version B = starless (Mellinger no-stars).*

#### 2. Planck 857 GHz — Synthetic Density

| Sub-layer | Content | Transfer |
|-----------|---------|----------|
| 2a | Planck 857 GHz inverse Lummask | **Subtract** |

This provides **synthetic plate density** to the Mellinger — the MWVO term for the
structural enhancement that Planck 857 gives via the Subtract transfer function.

Optional: Planck 353 GHz polarization — angle as colour over PI/I luminosity,
kept floating for comparison against dust (857), Hα, other maps.

#### 3. IRIS (Infrared Astronomical Satellite)

| Sub-layer | Content | Transfer |
|-----------|---------|----------|
| 3a | IRIS short RAB: R=IRIS 25 µm, G=avg(25+12), B=IRIS 12 µm | **Screen** |
| 3b | IRIS long RAB: R=IRIS 100 µm, G=avg(100+60), B=IRIS 60 µm | **Screen** |
| 3c | IRIS short point sources: same subtraction isolation as Mellinger | **Screen** |

*IRIS blooms*: IRIS point sources composited Screen to replace Mellinger point sources
in starless (Version B) contexts.

#### 4. Hα

| Sub-layer | Content | Transfer |
|-----------|---------|----------|
| 4a | SHASSA Hα (where coverage exists — absent at some galactic latitudes); single-band channel tinted with adjustment layer | **Screen** |

#### 5. ROSAT (X-ray)

| Sub-layer | Content | Transfer |
|-----------|---------|----------|
| 5a | ROSAT Soft/Broad/Hard RGB with pushed Lummask; given Tint adjustment layer | **Screen** |

**Pushed Lummask** = Curves nonlinear transform with midpoint **(128,128)→(128,190)**,
enhancing point-source contrast.

**All Tint adjustment layers:** specific colour, **saturation +66%, luminosity −33%**

*ROSAT: X-ray point sources primary use; diffuse low-energy channels possibly useful.
Intend to replace with eROSITA once data is worked with.*

---

## IWW Production Recipe

**Field:** 1.5°–12°; base survey: DSS2

> IWW = "a large IrenBLink with the DSS2" — NOT Mellinger.

### Preparation steps

1. **Correct POSS plate boundary artifacts** — scanning + mosaicking artifacts native
   to DSS must be corrected first, producing a continuous greyscale across tile boundaries.

2. **Separate DSS2 into diffuse + point-source layers** using the same subtraction method
   as Mellinger (Dust & Scratches → isolate stars → Screen).

3. **Add WISE** using the same processing applied to IRIS in the WWA:
   - Separate WISE into diffuse + point sources
   - WISE processed as Screen on top of DSS2 diffuse base
   - WISE W1/W2: trace stellar continuum, warm dust; good point-source detail at 3°
   - WISE W3/W4: diffuse emission, warm/hot dust structure

---

## Scale–Survey Matching Table

| Scale | Field | Recipe | Notes |
|-------|-------|--------|-------|
| WWA | 29° | Mellinger + Planck 857 + IRIS + Hα + ROSAT | Standard |
| IWW preferred | 12° | Same as WWA — Mellinger + Planck 857 + IRIS + ROSAT | Avoids WISE chunking; ROSAT coarse but usable |
| IWW with WISE | 12° | DSS2 + WISE W1–W4 | Only for very large phenomena: Vela SNR, Gum Nebula, Simeis 147, Virgo Cluster |
| IWW | 3° | DSS2 + WISE W1/W2 (point sources) + W3/W4 (diffuse) | W1/W2 point-source efficacy degrades at 900px near Galactic plane |
| IrenBLink | 0.125°–0.66° | Full WISE W1–W4; DSS2 base with multi-epoch blink stack | See IrenBLink pipeline |

---

## SkyView WISE Retrieval Constraints

### Empirical findings

- **At 12°:** The "9-chunk figure" is empirical. Preferred strategy for WISE at 12°
  is a **4×4 mosaic at 3° per tile (16 tiles)**, NOT 3×3 at 4° per tile.
  The 4° tile request is too heavy a burden on SkyView and fails more often.

- **At 3° × 900px:** WISE W1 and W2 lose point-source display efficacy. Especially
  problematic near the Galactic plane where the confusion limit already confounds
  depth perception and energy/matter distribution assessment.

- **At sub-degree IrenBLink (0.125°–0.66°):** Full WISE W1–W4 is most useful.

### Strategy decision tree

```
Field size?
├─ 29°  → Mellinger + Planck 857 + IRIS + Hα + ROSAT (WWA recipe)
├─ 12°  → Prefer WWA recipe (Mellinger + Planck 857 + IRIS + ROSAT)
│         Exception: only use WISE at 12° for Vela/Gum/Simeis 147/Virgo scale phenomena
│         If using WISE at 12°: 4×4 mosaic at 3° tiles (NOT 3×3 at 4°)
├─ 3°   → DSS2 + WISE; but note W1/W2 efficacy degrades at 900px in-plane
└─ <1°  → Full WISE most useful; standard IrenBLink pipeline
```

### Planck 857 behaviour across scales

Planck 857 holds its purpose well at both 29° and 12° × 2700px.
It is the best known tracer of cold and warm dust for context image purposes
and works reliably at both context image scales.

---

## MWVO Vocabulary Reference

| Term | Definition |
|------|------------|
| **Lummask** | Transparency mask built from a channel's own luminosity |
| **Pushed Lummask** | Curves nonlinear transform: midpoint (128,128)→(128,190); enhances point-source contrast |
| **Synthetic density** | The structural density enhancement that Planck 857 Subtract provides to the Mellinger |
| **IRIS blooms** | IRIS point sources composited Screen to replace Mellinger point sources in starless contexts |
| **IWW** | In-With-What: context image showing target within its immediate environment |
| **WWA / LCI** | Where-With-All / Large Context Image: shows target's position in Galaxy relative to the Galactic plane |
| **Galactic province** | The molecular cloud complex or ISM province a target belongs to (Ophiuchus MC, Taurus MC, etc.) |

---

## Canonical Province Differentiation (WWA purpose)

At 29° scale, the WWA legibly differentiates:
- Ophiuchus Molecular Cloud / Aquila Rift
- Orion A Molecular Cloud
- Taurus Molecular Cloud
- Perseus Molecular Cloud
- Cassiopeia / Cepheus clouds

These differ in galactic latitude, spiral arm membership, and plane geometry —
all visible and distinguishable at WWA scale.

---

## Training Reference

- Reference PSD for WWA: `C:\Users\astro\training two\LCI@ G_T_010,010 layered.psd`
- Training files: MWVO_Master_inventory
- Optimum layer order and transfer functions discovered empirically
- All flux raster channels: acquired in log scaling

*This document is the authoritative MWVO reference for Module Ib context image production.*
*Cross-reference with the memory file `/areas/ism-context-images.md` for the live knowledge base.*
