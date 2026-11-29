# Session 3 — narrative (2026-11-20 → 2026-11-29)

*SPHEREx DR1 / Euclid DR1 integration, skill v2, plugin, and the Rho Ophiuchi test case.*
*Companion to `JOURNAL.md` (facts per entry) and PRs #1–#3 (code). This file tells the story.*

---

## Sky area covered

One field: the **Rho Ophiuchi cloud complex** (Ophiuchus).

| | |
|---|---|
| Centre | RA 246.48°, Dec −24.38° (J2000) · l = 353.01°, b = +17.01° |
| Map size | **120′ × 120′ (2° × 2° ≈ 4 deg²)**, twice the 60′ IrenBLink field; Galactic TAN grid at SPHEREx's native 6.15″ |
| Actually filled | ≈ 88 % (the DR1 cutouts are tilted, so the square's corners are empty) |
| Earlier checks in the same field | 10′ cutouts from the cloud, then 60′ cutouts on ATOP, while verifying archive access |

Nothing else has been mapped. Five Orion fields already on the 18 TB drive
(`E:\survey\alcohols`: L1622, L1641-S, NGC 2023/2024, NGC 2068/2071, Ori B9) were only
listed, not processed. Rho Oph (b ≈ +17°) lies outside Euclid's Wide Survey, so no Euclid
data was used.

---

## What happened

**1. The trigger (Nov 20).** IRSA announced the SPHEREx DR1 and Euclid DR1 releases. SPHEREx
was judged highly relevant to MWVO (ice and PAH features, Galactic-plane coverage); Euclid
much less so, because its survey avoids the plane. Three steps were requested in order:
a design note, a retrieval module and a DR1 update of the ice-mapping skill, plus a notice
to ATOP, BTOP and CTOP.

**2. First build, from documentation only (Nov 22).** The cloud session could not read
IRSA's pages: a network allowlist was added, but the page reader still failed and direct
downloads were refused. The design note (`docs/irsa-dr1-integration.md`),
`pipeline/irsa.py` and **skill v2** were therefore built from search summaries plus
knowledge of the earlier Quick Releases, with every fact labelled by confidence. No Claude
session was running on any of the three machines, so the notice became a repo file,
`dispatch/DISPATCH-2026-11-22-skills-upgrade.md`. → **PR #1.**

**3. Live check against the archive (Nov 28, cloud).** With IRSA reachable, the
"unconfirmed" facts were tested, and several were wrong:

- `spherex_qr2` (the release Hora et al. used) is no longer served.
- The PSF extension is `EPSF`, not `PSF`.
- The spectral WCS must have its SIP sky-distortion terms disabled; left on, they shift
  every wavelength by ≈ 0.007 µm, about 20 % of a channel.
- DR1 adds artifact flag bits (20, 22–28; later 29).
- In Rho Oph the `SOURCE` flag covers 100 % of pixels, so background estimates need a
  tiered fallback.
- The all-sky cube is HiPS HEALPix tiles (512² px at 12.88″, ~321 MB each) with no cutout
  service; planes are read remotely by byte range.
- Euclid DR1 *is* searchable through IRSA after all.

The code, the skill and the dispatch were corrected; skill v2 records these as
live-verified rules.

**4. ATOP setup and verification (Nov 28).** Guided one command at a time. The repo lives
at `C:\Users\astro\uranodyne_repo` (CLAUDE.md had another path), and no `uranodyne` conda
environment existed. It was created (Python 3.11.15), and FITA and UranoDyne were installed
as editable packages. The tests, then discover (515 frames), fetch and cube all passed on
Windows, which cleared two long-standing CLAUDE.md blockers (conda env, FITA install).
**PR #1 merged.**

**5. Plugin (Nov 28).** Skill v2 plus five slash commands (`/spherex-collections`,
`-discover`, `-fetch`, `-cube`, `-verify`) became the Claude Code plugin `mwvo-spherex`,
and the repo became the plugin marketplace `mwvo`. → **PR #2, merged.**

**6. The Rho Oph test case (Nov 28–29).** Requested: CO₂ and PAH maps at twice the width,
all data kept, stored under the survey folder by field name, plus an answer on the
striping. An earlier attempt that deleted downloaded data was reverted. The new streaming
builder (`pipeline/spherex_maps.py`) was then:

- **Run in full in the cloud:** 445 frames considered, 397 cutouts kept (≈ 4.6 GB), 48 whose
  cutout misses the field.
- **Corrected using what that run showed:**
  - PAH needs a second detector (D5): its red continuum (3.80–3.90 µm) sits on the D4/D5
    edge, and D4 alone left the map striped by empty wedges.
  - The PAH line band stays at 3.24–3.34 µm; the narrow DR1 slice left 1 sample per pixel.
  - The CO₂ blue continuum moved to 3.95 µm, off the Brα hydrogen line at 4.052 µm.
  - Outlier clipping now compares each frame with the *others*; plain mean ± σ can never
    reject a lone outlier at these depths (max z = 1.5 at n = 4).
  - DR1 flag bit 29 `SATELLITE_HALO` is masked.
- **Re-run in production on ATOP** onto the 18 TB drive, at
  `E:\survey\Rho Ophiuchi\{raw data,process data}`. During this the drive moved from ATOP
  to CTOP and back. ATOP's results matched the cloud's exactly.

| Map | Frames | Filled | Median samples | Striping |
|---|---|---|---|---|
| CO₂ τ | 280 | 88.1 % | 3 | none (\|r\| ≤ 0.08) |
| PAH emission | 255 | 87.2 % | 2 | follows coverage (r ≈ −0.38), not banding (r ≈ 0) |

- **CO₂ τ** reaches ≈ 0.6 over L1688. Caveat: over the bright nebula the value may reflect
  the shape of the emission rather than ice absorption; treat it as structure only until
  it's checked against background stars.
- **The striping answer:** it's lack of overlapping coverage, not partial processing. Every
  frame is a fully processed DR1 L2 product (pipeline v27). 72 % of PAH pixels have fewer
  than 3 frames, so one frame's background offset can't be averaged out.

**7. Background matching (Nov 29).** One additive offset per frame per band, solved from
the overlaps on an 8× coarser grid, was added to remove the PAH stripes. Matched products
carry a `_bkgmatched` suffix so the unmatched maps are kept. "No overlap" results are now
remembered so later runs don't re-request them. The verification run was in progress when
this was written. → **PR #3** (map builder onto `main`), open, waiting on that run.

---

## Also found along the way

- **E:\survey holds 1,671 other SPHEREx L2 files** (1,172 distinct products) in
  `E:\survey\alcohols\{l1622,l1641s,n2023n2024,n2068n2071,orib9}\spherex`: an Orion
  project, not an older Rho Oph release. They were not reused (different sky). Their
  release version is still to be checked before any reuse.
- An unrelated earlier attempt at the maps existed on the branch (commit 0fb8ab9); it was
  reverted, not rewritten, because it deleted downloads by default.

## Open items

- [ ] Result of the background-matching run; tick it in PR #3; merge PR #3 (owner's call).
- [ ] ATOP re-run with background matching (reuses `E:\survey\Rho Ophiuchi\raw data`, no
      downloads).
- [ ] Upload `skills/spherex-ice-mapping-v2.zip` to claude.ai (Settings → Capabilities →
      Skills).
- [ ] Install the plugin on BTOP and CTOP:
      `/plugin install mwvo-spherex --marketplace Astroobserver11/uranodyne`.
- [ ] Check the CO₂ τ over the nebula against background-star photometry.
- [ ] Check the release version of the `alcohols` SPHEREx files.

## Where to look

| What | Where |
|---|---|
| Design note + live verification (§0) | `docs/irsa-dr1-integration.md` |
| Retrieval module | `pipeline/irsa.py` |
| Map builder | `pipeline/spherex_maps.py` |
| Skill v2 + commands | `claude-plugins/mwvo-spherex/` |
| Machine notice | `dispatch/DISPATCH-2026-11-22-skills-upgrade.md` |
| Per-entry log | `JOURNAL.md`, Session 3 and addenda |
| Products | `E:\survey\Rho Ophiuchi\process data\` (ATOP) |
