---
description: List IRSA collections (SPHEREx by default; pass "euclid" for Euclid)
argument-hint: "[filter text, default spherex]"
---
List IRSA SIA2 collections through UranoDyne.

House rules (MWVO): Windows 11, Anaconda Prompt, conda env `uranodyne`, repo
`C:\Users\astro\uranodyne_repo`. Run **one command at a time** and show its output
before the next. If the env is not active, run `conda activate uranodyne` first.

Filter text requested: "$ARGUMENTS" (if empty, use `spherex`). Run, substituting it:

```
python -m uranodyne.pipeline.irsa collections --filter <filter>
```

Then compare the result with `SPHEREX_COLLECTIONS` / `EUCLID_DR1_COLLECTIONS` in
`pipeline/irsa.py` (verified 2026-11-28: spherex_dr1, _dr1_cube, _dr1_deep, _dr1_cal,
_qr3, _qr3_deep; spherex_qr2 no longer served). Report any collection that appeared or
disappeared, and propose updating `irsa.py` and `VERIFICATION` if so.
