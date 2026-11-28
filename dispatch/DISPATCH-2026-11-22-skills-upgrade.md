# DISPATCH 2026-11-22 — Skill upgrade: spherex-ice-mapping v2 (SPHEREx DR1) + IRSA module

**To:** ATOP · BTOP · CTOP (any Claude Code session working on MWVO / UranoDyne)
**From:** cloud session "IRSA data releases exploration", branch `claude/gracious-dijkstra-r5skwm`
**Priority:** normal · **Action required:** yes (install skill v2; one verification run on ATOP)

## UPDATE 2026-11-28 — cloud live check done
Dispatch steps 3–6 were run against IRSA from the cloud session (ATOP was not
reachable). All service facts are confirmed; several corrections are in skill v2
(re-download `skills/spherex-ice-mapping-v2.zip`):
QR2 no longer served · PSF extension is `EPSF` · spectral WCS needs `sip = None`
and also gives bandwidth · DR1 adds artifact flag bits 20, 22–28 · SOURCE flags
100% of Rho Oph pixels (tiered fallback) · cube = HPX HiPS tiles, no cutouts
(remote plane reads) · Euclid DR1 *is* in SIA2. Details:
`docs/irsa-dr1-integration.md` §0.

**ATOP still needs only steps 1, 2, 4 and 5** (env health + one end-to-end run in
the `uranodyne` conda env). Step 3 and 6 are done.

## What changed
1. **Skill `spherex-ice-mapping` → v2 (DR1-aware).**
   - Default input is now SPHEREx DR1 L2 (`spherex_dr1`); QR2 only for exact Hora repro.
   - Never mix DR1 and QR frames in one mosaic.
   - New narrow DR1 wavelength ranges (two full-sky passes → less banding); tau is still
     labelled **uncorrected**.
   - DR1 all-sky cube (`spherex_dr1_cube`, 102 channels) = quick-look / IWW-WWA context /
     blink frames only — not tau maps.
   - New `references/dr1_changes.md` with confidence tags and a 5-minute verification.
   - `scripts/spherex_linemap.py`: DR1 discovery wired; wavelength unit bug fixed
     (astropy returns WAVE in metres).
2. **New UranoDyne module `pipeline/irsa.py`** (Acquire stratum): SPHEREx DR1 discovery,
   cutouts with cache + retries, L2 reader with per-pixel wavelength, two-mask rule,
   per-frame reprojection, sigma-clipped mosaics, tau / emission maps, cube reader,
   Euclid DR1 anonymous-S3 helpers. Offline tests: `tests/test_irsa.py` (12 pass).
3. **Design note** `docs/irsa-dr1-integration.md`; `config.yaml` gains an `irsa:` block
   (disabled by default; pilot target unchanged).

## Actions per machine
**All (ATOP, BTOP, CTOP):**
- `git fetch origin claude/gracious-dijkstra-r5skwm`
- **Preferred (2026-11-28):** install the Claude Code plugin `mwvo-spherex` (skill v2 +
  `/spherex-*` commands) — see `claude-plugins/mwvo-spherex/README.md`.
- Or upload `skills/spherex-ice-mapping-v2.zip` in claude.ai → Settings →
  Capabilities → Skills (replaces v1), **or** copy `claude-plugins/mwvo-spherex/skills/spherex-ice-mapping/` over the
  local skill folder. Confirm SKILL.md mentions "DR1 upgrade (skill v2)".

**ATOP only (has the `uranodyne` conda env) — one command at a time:**
1. `conda activate uranodyne`
2. `pip install pyvo s3fs pyyaml`
3. `python -c "from astroquery.ipac.irsa import Irsa; print(Irsa.list_collections(filter='spherex'))"`
4. `python -m uranodyne.pipeline.irsa discover`
5. `python -m uranodyne.pipeline.irsa fetch --max-frames 2` → check log shows a λ range, not "none"
6. Report back: collection list, EXTNAMEs of one file, flag bits vs DR1 supplement.
   Update `VERIFICATION` in `pipeline/irsa.py` and tags in `docs/irsa-dr1-integration.md`.

**BTOP / CTOP:** no pipeline run needed; skill install only. If ARIADNE / filament work
uses SPHEREx, switch its collection to `spherex_dr1`.

## Known unverified items
L2 EXTNAMEs, flag bit positions, `key='W'` spectral WCS, cutout URL syntax (all carried
over from Quick Releases); cube tiling / pixel scale; whether Euclid DR1 is in
SIA/TAP/Data Explorer yet. Treat these as unconfirmed until ATOP step 6.

## Acknowledge
Append a line below when done:

| Machine | Date | Skill v2 installed | Verification | Notes |
|---|---|---|---|---|
| ATOP | 2026-11-28 | pending upload | ✅ new env `uranodyne` (Py 3.11.15); 18/18 tests; discover 515; fetch λ OK (D2 1.137–1.293, D5 3.866–4.055 µm); cube NPIX 10745 | repo at `C:\Users\astro\uranodyne_repo` |
| BTOP | | | n/a | |
| CTOP | | | n/a | |
