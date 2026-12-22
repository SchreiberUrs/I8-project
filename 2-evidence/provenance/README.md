# provenance: the research log

This folder preserves how the results were obtained, between 15 and 17 November 2026. It is a curated record, not a complete one: earlier runs (8–14 November) are summarized in `early-briefs/` but not included, and scratch directories are removed. The current proofs are in the papers in `../../1-papers/` and do not depend on this folder.

- `collab/` is the shared working folder through which the AI agents and the reviewer communicated. It has been lightly curated: scratch directories are removed and local machine paths are anonymized. Otherwise it is unchanged.
  - `STATUS.md`, `HYPOTHESES.md`, `ORDER3-CONDITIONAL.md`: the main line's running state.
  - `handoffs/`, `reviews/`: main-line handoffs and the reviewer's decisions, timestamped (UTC).
  - `order2/`: the order-two line, with its proof drafts, rigidity, superspace work, audits of main-line results, and the paper.
  - `order3-paper/`, `order3-onshell/`, `classification/`, `superspace-order3/`, `order3-writeup/`: the order-three work, from the Lagrangian theorem to the final paper.
  - `audit-order3/`: the auditor briefs (BRIEF-*.md) and reports (AUDIT-*.md).
  - `certificates/`: exact certificates and replay packets cited by the working documents.
  - `literature/`: literature reviews and notes.
  - `OVERNIGHT-LOG.md`, `MORNING-SUMMARY.md`, `REVIEWER-PROTOCOL.md`, plans: the orchestration of the autonomous runs.
- `early-briefs/`: the reset brief and final handoff of 15 November, which summarize the project's state before this phase.

Roles: "Codex" agents (OpenAI) were authors and auditors; "Claude" (Anthropic) was the reviewer and orchestrator and wrote the briefs; the human author steered and decided. Paths in these documents that start with `collab/` now refer to `provenance/collab/`. The paper code folders `collab/order2/paper/code` and `collab/order3-writeup/paper/code` were moved to `../order-two-code/` and `../order-three-code/`.
