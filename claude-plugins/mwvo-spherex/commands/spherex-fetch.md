---
description: Download SPHEREx DR1 L2 cutouts for the target and check their wavelength maps
argument-hint: "[max frames, default 2]"
---
Fetch SPHEREx DR1 L2 cutouts (IRSA cutout service, cached under `data/spherex/`)
and read them with UranoDyne.

House rules (MWVO): conda env `uranodyne`, repo `C:\Users\astro\uranodyne_repo`,
**one command at a time**. Cutouts of the 60′ field are ~9 MB each — confirm with the
user before fetching more than 20 frames.

Frames requested: "$ARGUMENTS" (if empty, use 2). Run, substituting it:

```
python -m uranodyne.pipeline.irsa fetch --max-frames <n>
```

Check every frame line:
- λ must be a range, never `none` (none = spectral WCS failed → stop and investigate).
- The range must sit inside that detector's band.
- Fit-masked fraction is normally a few %; a jump means new flag behaviour.
- Any `flag X is bit N in file but M in FLAG_BITS` warning means IRSA moved flag bits:
  stop and update `FLAG_BITS` in `pipeline/irsa.py`.
Remember (skill spherex-ice-mapping v2): SIP must stay disabled on the spectral WCS,
SOURCE can flag 100% of pixels in nebular fields (tiered fallback is expected).
