---
description: Read H2O / PAH / CO2 planes of the SPHEREx DR1 all-sky cube for the target
---
Read feature planes from the SPHEREx DR1 all-sky cube over the `config.yaml` target.

House rules (MWVO): conda env `uranodyne`, repo `C:\Users\astro\uranodyne_repo`,
**one command at a time**.

Run:

```
python -m uranodyne.pipeline.irsa cube
```

Facts to check the output against (verified 2026-11-28): tiles are HiPS order-5 HPX,
512×512 px at 12.88″, ~321 MB each, so planes are read remotely by byte range
(no cutout service — HTTP 422 is expected if anyone tries one). Planes land at
≈3.033, 3.293, 4.257 µm. `BLANKCH` lists all-NaN channels (D3:17, D4:01). Rho Oph
is inside tile NPIX 10745.

Use the cube for quick-look, IWW/WWA context images and blink frames only — never
for τ maps (banding is baked into a regularised cube; see the skill).
