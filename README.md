# URANODYNE

**The observing engine. [FITA](https://github.com/Astroobserver11/MWVO_FITA) is what it writes.**

URANODYNE turns a *position on the sky* into a calibrated, co-registered,
provenance-stamped multi-wavelength FITA cube — and then turns that cube into
physical quantities carrying error bars and a trust class.

> FITA answers *"what did the instrument record?"*
> URANODYNE is what produces that answer.

---

## Four strata

| Stratum | Modules | What it does |
|---|---|---|
| **Acquire** | `skyview`, `surveys`, `hips`, `local_survey`, `hi4pi`, `edenhofer` | sky position → real bytes on disk |
| **Co-register** | `reproject`, `register`, `blink`, `irenblink` | many bands and epochs → one frame, aligned to sub-pixel |
| **Measure** | `calibration`, `photometry`, `sed_analysis`, `xray_absorption`, `paci` | aligned pixels → physical quantities with uncertainty and anchor class |
| **Emit** | `export`, `plugins/{ds9, samp_ds9, qfitsview}` | viewers, plots, animations, products |

## What it is not

- **Not the format.** `uranodyne` imports `fita`; the dependency never runs the
  other way, and the format kernel is installable and testable without this
  package.
- **Not the physics paradigm.** That belongs to the sibling FITO design. This
  measures; it does not adjudicate between paradigms.
- **Not a viewer.** It *drives* DS9 and qFITSView rather than replacing them.

## Quick start

```python
from uranodyne.pipeline import IrenBLink

ib = IrenBLink(ra_deg=299.901, dec_deg=22.721, radius_arcmin=20.0)
ib.fetch(); ib.reproject(); ib.register(); ib.compose()
ib.save("m27.fita")
```

```python
from uranodyne.calibration  import InstrumentDB, FluxCalibrator
from uranodyne.photometry   import aperture_photometry, stack_photometry
from uranodyne.sed_analysis import DualSED, export_sed_xlsx
```

## PACI — provenance that travels with the data

Every value and layer carries a ratified triple:

```
Citation  ·  Uncertainty  ·  Anchor Class
```

`MEASURED` — a directly measured native-resolution quantity, highest trust.
`SCOUTED` — a coarse prior from a low-resolution wide-field product, not yet
point-confirmed.
`ANCHORED` — a `SCOUTED` value reconciled against at least one `MEASURED` point
and promoted.

These are written into each layer's header, so the trust class survives
serialisation and compositing. Operations that combine layers **demote** to the
least-trusted input: trust never launders upward silently.

> Whether PACI belongs in the FITA *standard* is an open question. The standard
> assigns "derived quantities and their epistemic status" to the sibling FITO
> format, and `ANCHORCL` is epistemic status. Until ruled, it stays a URANODYNE
> convention carried in `extra_header` rather than a format requirement.

## Installation

```bash
pip install git+https://github.com/Astroobserver11/MWVO_FITA.git   # the format kernel
pip install git+https://github.com/Astroobserver11/uranodyne.git   # this package
```

Not on PyPI. `uranodyne` requires `fita`; the reverse is never true.

## Status

Working code driving real survey acquisition and multi-phase ISM analysis, but
**less hardened than the format kernel**: no CI, no conformance corpus, and its
test suite currently lives in the `fita` repository where it skips when this
package is absent. Moving those tests here is the obvious next step.

Part of the **MWVO** — the Multi-Wave Virtual Observatory.

## Licence

MIT.

## Claude Code plugin

The `mwvo-spherex` plugin (SPHEREx DR1 ice-mapping skill + `/spherex-*` commands) lives in
`claude-plugins/mwvo-spherex/`. Install it with:

```
/plugin install mwvo-spherex --marketplace Astroobserver11/uranodyne
```

See `claude-plugins/mwvo-spherex/README.md` for the local-clone install.
