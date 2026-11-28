---
description: Full SPHEREx DR1 verification on this machine (env, tests, collections, discover, fetch, cube)
---
Run the full UranoDyne SPHEREx DR1 verification, as done on ATOP on 2026-11-28.

House rules (MWVO): Windows 11, **Anaconda Prompt**, repo
`C:\Users\astro\uranodyne_repo`. **One command at a time; show each output and wait
for confirmation before the next.** Ignacio is learning the environment.

Steps:
1. `conda activate uranodyne` — if missing: `conda create -n uranodyne python=3.11 -y`,
   then `pip install -e C:\Users\astro\MWVO_FITA`, then
   `pip install -e ".[irsa,pipeline,dev]"` (from the repo folder).
2. `git pull` — stay on the branch the user is on.
3. `python -m pytest tests/test_irsa.py -q` → expect 18 passed.
4. `/spherex-collections`
5. `/spherex-discover`
6. `/spherex-fetch 2`
7. `/spherex-cube`

Finish by appending a short result to `JOURNAL.md` and, if this machine has a row in the
latest `dispatch/DISPATCH-*.md` acknowledgement table, filling it in. Do not commit or push
without the user's say-so.
