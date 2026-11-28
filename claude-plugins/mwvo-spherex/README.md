# mwvo-spherex — Claude Code plugin

SPHEREx DR1 toolkit for the Multi Wave Virtual Observatory (MWVO), packaged for
Claude Code on ATOP, BTOP and CTOP.

| Part | What it does |
|---|---|
| Skill `spherex-ice-mapping` (v2) | Hora et al. (2026) per-exposure ice (H₂O, CO₂, CO) τ maps and PAH / Brα emission maps from SPHEREx **DR1** L2 images, with the live-verified DR1 rules: SIP off on the spectral WCS, per-pixel bandwidth, DR1 artifact flag bits, SOURCE over-masking fallback, HPX cube (quick-look only), never mix DR1 and QR |
| `/spherex-collections [filter]` | List IRSA SIA2 collections (`spherex` default, `euclid` for Euclid DR1) |
| `/spherex-discover [config]` | DR1 L2 frames over the `config.yaml` target (Rho Oph: 515 frames) |
| `/spherex-fetch [n]` | Download *n* L2 cutouts and check their wavelength maps and flags |
| `/spherex-cube` | Read H₂O / PAH / CO₂ planes of the DR1 all-sky cube remotely |
| `/spherex-verify` | Full machine check: env → tests → collections → discover → fetch → cube |

The commands drive `python -m uranodyne.pipeline.irsa` and follow the MWVO rule of
**one command at a time**. They need the UranoDyne repo and the `uranodyne` conda env
(Python 3.11, `pip install -e ".[irsa,pipeline,dev]"`); the skill works on its own.

## Install

From GitHub (once this folder is on the repository's default branch):

```
/plugin install mwvo-spherex --marketplace Astroobserver11/uranodyne
```

Answer `y` to add the marketplace, then pick the user scope.

From a local clone (works on any branch, e.g. on ATOP):

```
claude plugin marketplace add C:\Users\astro\uranodyne_repo
claude plugin install mwvo-spherex@mwvo
```

Then restart Claude Code (or run `/reload-plugins`) and type `/spherex-` to see the commands.

## Versions
- 0.1.0 (2026-11-28) — skill v2 (DR1, live-verified on cloud + ATOP), five commands.

Method: Hora et al. 2026, arXiv:2603.12390 · Pipeline: Akeson et al. 2025, arXiv:2511.15823.
