# Brief: classification of low-weight first-order deformations of 11D supergravity

Written by Claude for a fresh Codex agent, 17 Nov 2026. You work on a research project, led by Urs, on the C∧I_8 (R^4) deformation of eleven-dimensional supergravity. Two other agents are running; do not edit their files.

## Background in six lines
- Order two is proved: existence, the D^6R^4 coefficient 10ct = 3λ² (matching the Chester–Pufu–Yin M-theory ratio), and rigidity (collab/order2/ORDER2-PROOF.md, RIGIDITY-order2.md).
- At order three a ten-point Ward identity gives an obstruction for the formal one-parameter β-deformation (collab/order3-paper/ORDER3-THEOREM.md), independently audited (collab/audit-order3/AUDIT-order3-theorem.md).
- In 11D all couplings are numbers times powers of ℓ_11. Write S^{[r]} for the coefficient of ℓ^r, of derivative degree r + 2. At weight 18 the master equation receives brackets {S^{[r]}, S^{[18−r]}} from *any* independent couplings, not only β³.
- The audit (§8) shows that on the decisive ten-point projection a pair of daughters contributes only if each has r = 3(k − 3) for its arity k. The possible pairs are (0,18), (3,15), (6,12), (9,9).
- (3,15) needs a four-leg daughter at r = 3. Every maximal four-point superamplitude is δ^16(Q)·f(s,t,u), of relative weight ≥ 6, so that channel vanishes. (6,12) uses the fixed lower branch; this is unaffected **unless** low-weight couplings change that branch.
- Open: (i) a pair of weight-nine six-leg tensors on a 5|5 split; (ii) whether couplings at weights 1–5 or 7–9 exist and alter the lower data.

## Principle
Exclude nothing by external expectation (parity, M5-brane anomaly cancellation, string-theory lore). A candidate is discarded only if 11D supergravity itself rejects it: no BV completion, triviality by a local field redefinition, or an obstruction at higher order. Treat parity-odd couplings on equal footing.

## Tasks, in priority order (verdict for each: established / established with finite checks / open)
**C1. Weight nine, the (9,9) channel (decisive).** Determine all first-order local BV classes at r = 9 (derivative degree 11), both parities, all starting valences, with gauge and antifield completion. At minimum, determine whether any has a nonzero **balanced six-leg extremal symbol** (the component entering the ten-point projection; see ORDER3-THEOREM.md Appendix A for the definitions of weight, extremal component and balance). If such a class exists, compute the sewn (9,9) contribution to the separating functional (the 950 functional, D2/D9 conventions) and whether it can cancel the lower source. **If it can, stop and report at once.**

**C2. Weight three and the parity-odd C∧G_4∧p_1(R).** Literature: Souères–Tsimpis arXiv:1612.02021 §3.2; Tsimpis hep-th/0407271 eqs. (4.11)–(4.17).
(a) Is the first-order class trivial, i.e. the BV transform of the local redefinition C → C + aℓ³Q_3(ω), dQ_3 = tr R², with transported Lorentz law? Or is there an independent nontrivial r = 3 class of either parity?
(b) At order a² (r = 6), show whether the master equation forces the companion ½a²C∧p_1∧p_1 (completing the square ½(G_4 + a p_1)²), so that "C∧G∧p_1 alone" is inconsistent.
(c) State the consequence in superspace Bianchi form: dG_7 = ½(G_4 + a p_1)² + βI_8, up to rearrangement, and that a is locally a field redefinition but globally the flux-quantization shift.

**C3. The other weights r = 1, 2, 4, 5, 7, 8**, both parities. For each, decide whether nontrivial first-order classes exist. Use, among others:
- the structure δ^16(Q)·f(s,t,u) of four-point superamplitudes (even relative weights ≥ 6; f linear vanishes at r = 8);
- three-point uniqueness of maximal supergravity;
- the 16-derivative floor of full-superspace D-terms;
- the degree-eleven/twelve stationary-cohomology machinery of the order-two rigidity proof (RIGIDITY-order2.md, H^{11}(T_N, d)), rerun at the appropriate weights;
- Brandt's 11D results, as cited in ORDER2-PROOF.md;
- Wang–Yin arXiv:1505.05861, treating their F-term exhaustion as a conjecture, not an input.

**C4. Consequences.** For every nontrivial class found in C1–C3:
- its effect on the lower data in the (6,12) channel, i.e. the five- and seven-leg tensors at r = 6 and r = 12;
- its effect on the order-two results (D^6R^4 coefficient, rigidity);
- whether the one-scale order-18 equation could then be solved.
If no nontrivial classes exist, or all are trivial, state the one-scale extension of the order-three theorem precisely.

## Output and rules
- Deliverable: collab/classification/CLASSIFICATION.md. Start with a one-paragraph verdict, then C1–C4, then certificates (exact arithmetic) and replay instructions.
- Post a handoff in collab/classification/handoffs/ after each of C1–C4, and every 2–3 hours, each ending with a short "Strategy reflection". Continue without waiting.
- Work only in collab/classification/. Scratch outside collab, deleted when done. Never extract the large archives in the I8 folder wholesale (disk space is limited). Do not modify other agents' files or the certificate directories.
- Exact arithmetic; high effort; no helper agents.
