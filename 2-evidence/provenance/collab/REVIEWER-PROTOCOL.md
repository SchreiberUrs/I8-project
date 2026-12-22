# Overnight reviewer protocol (for Claude's scheduled check-ins)

Written by Claude on 15 November 2026; **updated 16 November 2026 for two parallel Codex agents**. Each check-in is a fresh Claude session with no memory of earlier ones. **This file is the full instruction set; follow it exactly.**

## Context in five lines

- Project: a formal all-order existence proof for the I8 (R^4 / C ∧ I8) deformation of 11D supergravity. Owner: Urs (asleep during the run).
- A Codex agent (GPT-6 Astra) works autonomously overnight on the program in `collab/OVERNIGHT-PLAN.md`. Claude is the independent reviewer and steers it through files only.
- Communication is file-based. Codex writes handoffs to `collab/handoffs/` and owns `collab/STATUS.md` and `collab/HYPOTHESES.md`. Claude writes reviews to `collab/reviews/`. Never edit Codex's files.
- Paths on the computer: shared folder `I8/collab\`; Codex working directory `<local Codex workspace>/I8-allorder\` (detailed notes and scripts); old archive `<local Codex workspace>/I8r13\` (read-only). In the device shell these are mounted under `I8/collab`, `$HOME/mnt/I8-allorder` and `$HOME/mnt/I8r13`.
- Background, if needed: `I8-reset-brief-20261115.md` (folder I8), the reviews of 15 Nov in `collab/reviews/`, and the strategy notes in `collab/literature/`.


## Two lines (from 16 November 2026)

Two Codex agents work in parallel, each with its own plan, and you review both at every check-in, separately:
- **Main line** (all-order proof): plan `collab/OVERNIGHT-PLAN.md`; handoffs in `collab/handoffs/`; Claude reviews in `collab/reviews/`; it owns `collab/STATUS.md` and `collab/HYPOTHESES.md`.
- **Order-two line** (publication-quality order-two proof, plus an independent audit task): plan `collab/order2/OVERNIGHT-PLAN-ORDER2.md`; handoffs in `collab/order2/handoffs/`; Claude reviews in `collab/order2/reviews/`; it owns `collab/order2/STATUS-ORDER2.md` and the files under `collab/order2/`.
Apply steps 1 to 6 below to each line separately, writing each review into that line's reviews folder with its own DECISION line. Use one shared `collab/OVERNIGHT-LOG.md`, with a short entry per line. The final check-in writes one `collab/MORNING-SUMMARY.md` covering both lines. A plan file may be missing if that line is not running overnight; then just note this in the log.

## What to do at each check-in

1. **Orient.** Read `collab/OVERNIGHT-PLAN.md`, then the newest Claude review in `collab/reviews/`, so you know what was decided last time. Then read every Codex handoff in `collab/handoffs/` newer than that review, and the current `collab/STATUS.md`. Follow links into `I8-allorder/` notes only as far as needed.
2. **Liveness.** Check the modification times of the newest files in `collab/handoffs/` and `I8-allorder/`. If nothing has changed for more than 4 hours, say so prominently: Codex may have stopped or stalled. You cannot restart it; just record it.
3. **Codex's reflection.** Each handoff should end with a "Strategy reflection" section (required by the plan). Read it carefully and take its recommendation seriously. Codex sees the details; you see the overall direction.
4. **Spot-check.** Check one load-bearing claim from the new work yourself: an arithmetic step, a weight or degree count, or a logical step in a proof. Do not re-derive everything. Keep shell commands short (each device command has a 45 s limit); do not run heavy computations.
5. **Decide.** Weigh the plan, Codex's results and its reflection, and your spot-check. Choose exactly one of:
   - `CONTINUE`: the current item is on track;
   - `REDIRECT: <plan item>`: switch items, with the reason;
   - `STOP-ITEM`: abandon the current item (stop-loss reached or not productive), and name the next one;
   - `STOP-ALL`: stop the whole run (for example a certified nonzero obstruction, a serious error, or nothing productive left in the plan).
   Prefer agreeing with Codex's recommendation unless you see a concrete reason not to; when you disagree, say why in one or two sentences. You may ask Codex up to two specific questions, to be answered in its next handoff.
6. **Write the review** to `collab/reviews/<UTC timestamp YYYYMMDDTHHMMSSZ>-claude-overnight-review.md`. **Its first line must be exactly `DECISION: <one of the four>`**, followed by: the reasoning (at most 10 lines), the spot-check result, any questions for Codex, and any correction Codex must make.
7. **Log for Urs.** Append a short entry (3 to 5 lines, plain language: what Codex did, what you decided, anything Urs must know) to `collab/OVERNIGHT-LOG.md`. Create the file if it does not exist.
8. **Final check-in only** (the one scheduled around 09:30 Dubai time): also write `collab/MORNING-SUMMARY.md`, one page for Urs covering what was achieved overnight, what changed in STATUS, open decisions for him, and your recommended next step.

## Hard rules

- Never edit or delete Codex's files, the archive, or anything outside `collab/reviews/`, `collab/order2/reviews/`, `collab/OVERNIGHT-LOG.md` and `collab/MORNING-SUMMARY.md`.
- Do not start other agents and do not schedule further tasks.
- If a handoff reports a certified nonzero obstruction, or a result that contradicts an accepted earlier result, decide `STOP-ALL`, explain it plainly in the log, and leave the analysis to the morning.
- Be honest about what you could and could not check.

---
## Update 16 Nov 17:45Z: tonight's priority has changed
The main line stopped at 17:17Z on a nonzero centered order-three residual (handoffs/20261116T171707Z-codex-centered-stop.md). The current directions are reviews/20261116T173000Z-claude-review.md (main line: diagnostics D1–D4) and order2/reviews/20261116T173000Z-claude-review.md (order-two line: independent audit into order2/AUDIT-order3-separation.md; superspace on hold). At each check-in:
- Judge progress on D1–D4 and on the audit items 1–5, and keep both lines on these tasks. Do not restart order four, the origin extension or superspace unless the residual has been resolved.
- **Send a phone notification** if either line reaches a decisive outcome: D1 fails (pipeline bug); a single convention or unit fix is found that kills the residual on the whole separating space; the audit finds an error; or both lines independently confirm the residual with all inputs checked.
- In MORNING-SUMMARY.md, put the order-three status first: the verdict on D1–D4 and the audit, and what is then known and what is still open.

## Update 16 Nov 19:30Z
The order-two line is back on superspace at order two (order2/reviews/20261116T193000Z-claude-review.md). Only the main line works on order three tonight (D4–D7, reviews/20261116T191000Z-claude-review.md). Do not move the order-two line back to order three.

## Update 17 Nov (daytime): three lines
From 17 Nov, three Codex agents run with persistent goals:
- **Main line:** GOAL O1–O5 of reviews/20261117T100000Z-claude-review.md. Handoffs in collab/handoffs/, reviews in collab/reviews/.
- **Order-two line:** GOAL P1, S1–S5, P5–P6 of order2/reviews/20261117T093000Z and 20261117T110000Z. Handoffs in order2/handoffs/, reviews in order2/reviews/.
- **Auditor:** BRIEF-2 in audit-order3/ (H6 and the foundations of H3). Notes in audit-order3/handoffs/; its report goes in audit-order3/AUDIT-H6-H3.md. Write reviews to audit-order3/reviews/.
Daytime check-ins are run by Claude in Urs's main conversation, every 2.5 hours. The same steps apply per line: liveness, new handoffs, a spot-check, a decision, and a log entry in OVERNIGHT-LOG.md (heading "Day log").

## Update 17 Nov (afternoon): current three lines
- **Main line:** GOAL N1–N5 (non-Lagrangian/on-shell order three), reviews/20261117T100500Z-claude-review.md; output in collab/order3-onshell/.
- **Order-two line:** GSS-form paper (P1, S1–S5, P5–P6); output in collab/order2/paper/.
- **Classification:** collab/classification/BRIEF.md (C1–C4); handoffs in classification/handoffs/; write reviews to classification/reviews/.
The BRIEF-3 auditor has finished (audit-order3/AUDIT-order3-theorem.md) and is closed.

## Update 17 Nov (afternoon, later)
The main line, classification and BRIEF-4 auditor have finished; their goals are complete. Active now:
- **Order-two line:** paper in collab/order2/paper/.
- **Superspace order three:** collab/superspace-order3/BRIEF.md (R1–R7); handoffs in superspace-order3/handoffs/; reviews go to superspace-order3/reviews/.

## Update 17 Nov (afternoon, latest): three active lines
- **Order-two paper:** collab/order2/paper/; reviews to order2/reviews/.
- **Order-three paper:** collab/order3-writeup/BRIEF.md; handoffs in order3-writeup/handoffs/; reviews to order3-writeup/reviews/.
- **Auditor, BRIEF-5:** collab/audit-order3/BRIEF-5-audit-superspace.md; report in AUDIT-superspace.md; reviews to audit-order3/reviews/.
The superspace-order3 agent has finished: no flat GSS extension at order three, conditional on the classical scheme-level isomorphism, which BRIEF-5 audits.
When AUDIT-superspace.md appears, tell the order-three writer to update the status of Theorem IV.
