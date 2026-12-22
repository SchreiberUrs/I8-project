# BRIEF: decisive check of the NOTE-B-0005-9 rank inconsistency (2234 > 2231)

Controller brief, 19 Nov 2026. For a fresh Claude agent (Opus, effort "extra"). Work folder: `I8-workspace/work/note9-check/` (write only there).

## Background
In the seven-field analysis of the I8 project, track B computed, on the same leading angular-two target T of dimension 2231 (= 184 + 941 + 1106, as in the released CHI9 sizing), two families:
- **rotation rows R**: necessary rotation (four-span) equations. NOTE-B-0005-8 has rank 1436; NOTE-B-0005-9 adds 15 rows from labels 422/440, giving rank 1451;
- **correction columns C**: contact-image corrections. The released CHI9-SEVEN uses 761 of them (340 + 418 + 3); NOTE-B-0005-7 has 779; NOTE-B-0005-8 adds four "four-bridge" hook columns, giving 783.

Valid necessary equations annihilate every genuine correction column (corrections are obstruction values of exact, hence closed, cochains). So rank R + rank C ≤ dim T. But 1451 + 783 = 2234 > 2231. Track B put the improved bounds (≤ 756, 102, 33, 13) on hold and never located the cause.

The public bound dim H¹_rigid(7) ≤ 1472 = 2231 − 761 + 2 (released in `I8/2-evidence/CLAIMS.yaml`, item `open-chi9`, and in CHI9-SEVEN) uses the same target and the released 761 columns. The G2 audit of paper 3 (`work/audit-paper3-g2/AUDIT-paper3-g2.md`, §1 and §4.3) found every combination with only the released 761 consistent (1451 + 761 = 2212), so the public bound is probably safe, but not proved. It names this decisive check.

## Task
**N1. Product test.** Evaluate all 1451 rotation rows on all 783 correction columns, at common flags and in a common normalization, exactly (over Q, or modulo several large primes with denominators invertible; say which). The product R·C must vanish identically.
- If it vanishes: then rank R + rank C ≤ dim T forces dim T ≥ 2234, i.e. the target count 2231 is too small, OR one of the ranks is overcounted. Recompute rank R, rank C and dim T independently and determine which.
- If it does not vanish: localize the nonzero blocks (which row families × which column families). Decide whether the fault lies in (a) the 15 new 422/440 rows, (b) the four new bridge columns, (c) the released 761 columns, or (d) a normalization mismatch between rows and columns.

**N2. Consequence for 1472.** State plainly whether the released bound 1472 stands, changes (give the corrected value), or loses its proof. Cases (a), (b), (d) leave it standing; an undercount of T or a fault inside the released 761 changes it.

**N3. Consequence for the held bounds** (756, 102, 33, 13): which, if any, can be restored.

## Inputs
- Track B: `loop/two-loop-B/outbox/NOTE-B-0005-1.md … NOTE-B-0005-17.md` (especially 4–9), `REPORT-B-0005.md`, `REPORT-B-0006.md`, `loop/two-loop-B/handoffs/` (the 18:03 handoff of the B5 period), and the scripts in `loop/two-loop-B/work/` named `B5_*` (e.g. `B5_fourspan_*`, `B5_merge_certificate.py`, `B5_overlap_replay.py`, `B5_overlap_hook.py`, `B5_sixplane_11_sizes.py`, `replay_B5.py`).
- Released: `I8/2-evidence/` CHI9 and CHI9-SEVEN documents and `CLAIMS.yaml` (read-only).
- G2 audit: `work/audit-paper3-g2/` (its `out/g2_small_checks.txt` has the rank-sum bookkeeping).
- **Private archive modules.** Several B5 scripts import modules and data from Urs's private Codex archive. The controller is copying the needed files into `I8-workspace/archive/` (see `archive/README.md` there once present, with a path map). Use those copies. If something you need is missing, list it in your report rather than reaching outside the workspace.

## Rules
- Write only in `work/note9-check/`. Everything else is read-only, especially `loop/` (tracks A and B are running) and public `I8/`.
- To run others' scripts, copy them into your folder (or a scratch copy) and patch paths there; never edit originals.
- Exact arithmetic for claims; modular ranks only as certified lower bounds with the primes stated. Independent code where possible. Record SHA-256 of every input used.
- No helper agents. Sober labels (verified / gap / error). No human expert has reviewed any of this.
- Budget: about 4 hours. If the full product is too expensive, do the decisive sub-blocks first: the 15 new rows on all 783 columns, all 1451 rows on the 4 new columns, then the rest.

## Deliverable
`work/note9-check/REPORT-note9.md`, verdict first: (i) inconsistency resolved, with its cause; (ii) consequence for 1472 (stands / changes to … / unproved); (iii) held bounds; (iv) replay instructions and hashes. Write a handoff in `work/note9-check/handoffs/` if interrupted.
