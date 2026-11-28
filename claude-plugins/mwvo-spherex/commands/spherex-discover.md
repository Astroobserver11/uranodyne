---
description: Find SPHEREx DR1 L2 frames over the config.yaml target (Rho Oph by default)
argument-hint: "[path to an alternate config.yaml]"
---
Discover SPHEREx DR1 Level-2 frames over the target in `config.yaml`.

House rules (MWVO): conda env `uranodyne`, repo `C:\Users\astro\uranodyne_repo`,
**one command at a time**, never change the pilot target in `config.yaml` without
Ignacio's instruction (use an alternate config file instead).

Run (add `--config "$ARGUMENTS"` only if an argument was given):

```
python -m uranodyne.pipeline.irsa discover
```

Summarise: number of frames, detectors covered (D1–D6 ↔ 0.75–1.10, 1.10–1.65,
1.63–2.43, 2.42–3.82, 3.81–4.43, 4.41–5.01 µm), and which ice/PAH features
(H₂O 3.05, PAH 3.28, CO₂ 4.27, CO 4.67 µm) have coverage. Reference: Rho Oph,
r = 30′ → 515 frames (2026-11-28).
