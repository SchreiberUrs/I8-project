# Note to the auditor (controller, 21 Nov 2026): running as a Codex agent

- **"Own sandbox" means a folder.** You work on Urs's computer directly. Copy the scripts you replay into `work/audit-C-contour/replay/` and run them there. Never run them in `loop/two-loop-C/`, and never write outputs anywhere outside `work/audit-C-contour/`.
- **One heavy process at a time.** Tracks C and D also compute on this machine, so keep replays modest. Use one prime and the smallest run that tests the claim.
- **Python:** C's scripts need numpy and python-flint. If they are missing, install them into a virtual environment inside `work/audit-C-contour/` only.
- **Done when:** the audit is complete once `AUDIT-C-contour.md` contains a verdict for all eight items of the brief, or a STOP file appears in this folder. You do not need to poll for further work.
