# vendor/: archive modules and data used by the replays

Copies of files from a private agent archive of 5–10 November 2026, which several replays of tracks A and B (B4, B5, B6, B7, A9–A12 and others) import or read. The layout under `Codex/` mirrors that archive. The selection (1,564 files) was made in the project workspace on 19 November 2026 by a static trace of the replay scripts (imports, file-name literals, f-string and glob prefixes); `REFERENCED-BY.json` gives, for each file, the first script that references it, and `PREFIX-PATTERNS.json` the prefixes used. `MANIFEST-sha256.txt` lists the SHA-256 of every file as copied.

Added at release packaging: `Codex/i8u4/…/agent-1-unique-fivepoint-amplitude/amplitude_formula.py`, taken from the project's archive `I8-all-order-handoff-20261110.zip` (folder `agent2/`, which the G2 audit used; the original path named `agent2-new/`).

Changes for the release: absolute local paths inside these files were replaced (see `../REDACTED-HASHES.tsv`); the files therefore differ from `MANIFEST-sha256.txt` where a path was replaced. Archive files referenced by the vendored modules but not selected are shown as `<private-archive>/…` and are not released. Not copied: a vendored SciPy wheel (install SciPy instead).
