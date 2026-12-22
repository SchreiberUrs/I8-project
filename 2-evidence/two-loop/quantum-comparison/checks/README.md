# The companion's load-minor check

Q, after Corollary 11.7, states that at b = 2 the minor D_Z lies in 𝔡₅(H)², verified exactly on four theta shapes, and that D_Z vanishes to order exactly two about a random four-plane, and cites the script `notes/checks/load-minor-check.py` of its working notes. That script was not in any public archive. It is published here unchanged, with the log of a run on 22 December 2026 and a run record (`RUN.md`).

Run as `python3 -I -B load-minor-check.py > load-minor-check.log` with Python 3 and SymPy; it is seeded, so the log is reproducible. `SHA256SUMS` lists the checksums. Its output is "load-minor checks pass; lowest order about a four-plane: 2".
