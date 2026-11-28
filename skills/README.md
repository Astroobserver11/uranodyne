# MWVO skills kept with UranoDyne

The skill source now lives inside the Claude Code plugin, so the skill, its commands
and the code that realises it change together:

| Skill | Version | Source | Implemented by | claude.ai upload |
|---|---|---|---|---|
| `spherex-ice-mapping` | v2 (DR1, live-verified 2026-11-28) | `claude-plugins/mwvo-spherex/skills/spherex-ice-mapping/` | `pipeline/irsa.py` | `skills/spherex-ice-mapping-v2.zip` |

- **Claude Code (ATOP/BTOP/CTOP):** install the plugin — see `claude-plugins/mwvo-spherex/README.md`.
- **claude.ai / Claude app:** Settings → Capabilities → Skills → upload the zip.

Rebuild the zip after editing the skill (from the repo root):
`python -c "import shutil; shutil.make_archive('skills/spherex-ice-mapping-v2','zip','claude-plugins/mwvo-spherex/skills','spherex-ice-mapping')"`
