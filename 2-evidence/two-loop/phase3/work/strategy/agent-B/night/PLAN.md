# Night plan (FOLLOWUP-004)

Strategy agent B, 21 November 2026, 22:35Z. Result due in `outbox/RESPONSE-004.md` by 05:00Z. Notes in `night/PROGRESS-NNN.md`. Compute cap: about 1 CPU-hour per run, 4 in total.

## Order of work

1. **Item 1, the one-loop ambiguity.** First the argument from the gradings and from the reflection symmetry (no computation). Then a numerical computation of the unconstrained space in its simplest block (six vector legs, 11 derivatives), with a prediction made beforehand: dimension 3. Higher blocks only if cheap.
2. **Item 2, the second-order tensor.** Scope to be decided after item 1; the full independent solution needs a basis of seven-leg tensors (the release counts 1,180 coordinates) and is probably too large for one night.
3. **Item 3, the engine control.** Only if time remains.

## Where things are (for resuming after an interruption)

- Cloud scripts: `<private-archive>/night` (new), `<private-archive>/s0/scripts` (`e510.py`, `quintic_release.py`, `s0_quintic.py`).
- Deliverables: `/mnt/user-data/outputs/agent-B/night/`, committed to `agent-B/night/` on Urs's computer.
- State of each item: see the latest `PROGRESS-NNN.md`.
