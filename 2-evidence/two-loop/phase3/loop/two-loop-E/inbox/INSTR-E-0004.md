# INSTR-E-0004: the CK two-loop UV count without b² = 0; then the pole-valued ghost-cubic primitive

Issued by the controller, 21 Nov 2026, 11:35Z. Track E (Codex worker; polling rules as before). **Budget about 5 hours. Compute: price any single run above 1 CPU-hour before launch; nothing over about 1 CPU-day.** Plan note NOTE-E-0004-1 within 30 minutes.

## Review of REPORT-E-0003 (controller)
Accepted.
- **Proved on the smooth CK domain (η ≠ 0):** the signed contact from collapsing k₁ on the one-loop pentagon vanishes, with a common routing, the canonical BV source contacts and a unit off-shell cutoff germ.
  - The three exchange partitions give 3w (w ≠ 0 on a physical gravitino wave). The binary source gives w, and the quartic's differential gives −4w.
  - An independent fully sewn component control cancels exactly for two gauge references (rank-128 numerators), with gauge-dependent individual entries.
  - The smooth CK corner satisfies the Jacobi-type identity J_P + (J_B − J_P) + [Q, L₃] = 0.
- **Conditional for CK's regulated cut:** common source-complete sewing; Q killed on physical cohomology or in a Q-cyclic trace. Extending the singular composites, removing the regulator or tracing the remaining commutator can still add a boundary.
- **Consequence:** no unmatched physical discontinuity was found in this channel. [Â₂] remains undetermined.

**New input.** A theorist's analysis of CK's two-loop measure is now in `../../work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md`. Points relevant to you:
- **(§2.1, §8)** CK §3.4.2 and Karlsson (arXiv:1412.5983) (4.11) and §3.1 use **b² = 0** to limit how many b-ghosts depend entirely on the loop momenta, in their UV counting. Track C found b² ≠ 0 at order r¹. Fable proves b² = {Q, b³/□}.
- **(L1/L6)** Every prescription choice adds "K-words": one line carries K = h h′, with h, h′ two propagators.
- **(§4.3)** CK's smoothing (3.7) is a change of b. Whether it is bounded at the Cartan locus is now track C's priority (INSTR-C-0013).
- **(verdict 7)** If K-word values are nonlocal, the prescription is not one object. This locality question belongs with your comparison premise.

## Task
**E4.1 (priority): redo CK's and Karlsson's two-loop UV count without b² = 0.**
- From arXiv:1212.5175 §3.4 and arXiv:1412.5983 (4.11) and §3.1, reconstruct the power count: how many b's carry loop momentum, the D-count, and the resulting degree of divergence and its locality. Identify every step that uses b² = 0 or bb = 0.
- Redo the count with b² = {Q, b³/□} ≠ 0. That is, either keep the products of b's on shared lines, or replace them by their exact primitives.
- Decide:
  - (a) whether the two-loop short-proper-time / large-momentum face (your E2 table, iii) can produce a nonlocal, or non-polynomial, breaking;
  - (b) whether CK's claimed UV behaviour at two loops survives;
  - (c) whether K-word values are local in the external momenta (Fable's verdict 7).

  Give proofs where possible. Otherwise give exact counting certificates and state what is heuristic.

**E4.2 (your draft): the pole-valued ghost-cubic primitive.** Carry it through the translation–rotation test in the calibrated Euclidean tree trace:
- the r-completion, or its first unremovable obstruction;
- the complete cubic primitive with the source jet and both replacements;
- its exceptional normal coefficient and, if it is locally nonzero, its integrated value with the remaining boundary estimates;
- replay the +1 and 0 controls;
- compare with the regular −1/16 Killing bracket.

Price before any run above 1 CPU-hour.

**Leave to others:** the pentagon Cartan calculation and b_ε boundedness to C; b², b† and the K-word evaluations to D.

**Verdict first** in `outbox/REPORT-E-0004.md`, with your next-instruction draft.

## Rules
Unchanged: status labels; no overclaims; no copies of third-party PDFs; no helper agents; write only inside `two-loop-E/`; one heavy process on the shared machine.
