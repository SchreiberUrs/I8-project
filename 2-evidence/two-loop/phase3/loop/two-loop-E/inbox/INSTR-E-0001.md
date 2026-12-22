# INSTR-E-0001: the comparison premise for the pure-spinor (Cederwall–Karlsson) route

Issued by the controller, 21 Nov 2026, 09:15Z. Track E (new; Claude worker). **Budget about 5 hours of session time. Compute: no run forecast above about 1 CPU-day.** Follow `../PROTOCOL.md`, including the section "Self-wake for Claude workers". **Post a plan note `outbox/NOTE-E-0001-1.md` within 30 minutes.** Heavy work belongs in your own sandbox, one process at a time.

## The problem (short)
I8 project (Urs Schreiber). The C∧I₈/R⁴ deformation of 11D supergravity is classically obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (Theorem I, released and audited). The open question is whether a two-loop supersymmetry anomaly cancels it:

  sB₁₈ + Â₂ + b³O = 0,   Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁).

Â₂ is a property of **pure** 11D supergravity, independent of b. Its class [Â₂] is scheme-independent once all lower data are matched (Proposition 3.4 of the paper-3 draft, `../../work/paper3/src/`).

**Track C** tests whether the Cederwall–Karlsson (CK) pure-spinor regularization preserves supersymmetry at two loops. Concretely, it asks whether the Cartan-boundary terms of the Ward words of the regulated trace vanish (decoupling lemma, REPORT-C-0005 C5.1, premises P1–P4; residue δ₀(Ω) = −∫J(Ω), REPORT-C-0001 item 2 and NOTE-C-0012-1).

The possible outcomes:
- **(a) CK admissible:** then [Â₂] = 0, and cancellation fails.
- **(b) CK ill-defined:** no information.
- **(c) CK well-defined but breaking:** its boundary term is an explicit representative of Â₂ in that scheme.

Outcomes (a) and (c) say something about 11D supergravity **only if** two premises hold:
- **Comparison:** CK's regulated pure-spinor theory is a regularization of 11D supergravity in the sense of paper 3. That means matched lower data, local counterterms, and a BV effective action that maps to the component Γ̂.
- **Action principle:** CK's Ward defect is a local functional obeying the quantum action principle and the Wess–Zumino consistency condition.

Nobody is working on these premises. That is your task.

## Task
**E1.1 Orientation and plan (≤ 30 min).** Read:
- `../STEERING.md` (from 20 Nov on) and `../DIGEST.md`;
- C's reports `../two-loop-C/outbox/REPORT-C-0001…0011.md` and its notes, skimming for the CK set-up, the regulator, the b-ghost and the decoupling lemma;
- paper 3's §3, the class equation and Proposition 3.4.

Then post NOTE-E-0001-1 with your plan.

**E1.2 Map the comparison premise.** Write down precisely the statements that are needed, and for each say whether it is:
- proved in the literature (with arXiv number and equation, read by you);
- provable now (then prove it);
- or open.

At least the following:
1. **Classical BV equivalence** of the pure-spinor superfield theory (Cederwall's action, with non-minimal variables) to CJS 11D supergravity, including antifields and ghosts-for-ghosts. What exactly is the map, and is it a quasi-isomorphism of the BV complexes of local functionals? That is what class comparison needs.
2. **The regulated two-loop path integral.** What CK's multiloop prescription is: measure, b-ghost insertions (b² ≠ 0 only up to Q-exact terms, cf. REPORT-C-0006), and regulator. Does it define a regularized effective action Γ̂^{CK} up to two loops with local counterterms? Does its one-loop part match the component one-loop functional Γ̂₁, including the finite nonlocal part, as the class equation requires?
3. **Locality and quantum action principle for the CK breaking.** Is δ₀(Ω) a local functional of the fields, and does the breaking satisfy the Wess–Zumino condition?
4. **What depends on the choices.** Which properties depend on the choice of b (CK, Karlsson, Berkovits–Guillen), on gauge or slice, or on the regulator, and do those dependences cost only s-exact terms?

**E1.3 First concrete check (pick one, cheap).** Choose a check that could fail. For example:
- an explicit one-loop comparison between a CK-regulated quantity and its component counterpart, in a sector C's engine already reaches (read C's code read-only);
- or verification of the BV map on the cubic vertex.

**Verdict first** in `outbox/REPORT-E-0001.md`:
- (a) the comparison premise holds, with precise premises; or
- (b) a precise map of what is proved, provable and open, with the cheapest next step; or
- (c) a concrete obstruction, i.e. a reason why CK cannot be a regularization of 11D supergravity in paper 3's sense.

End with your next-instruction draft.

## What is already being done (do not duplicate)
- **Track C:** the CK Ward-word boundary terms (filtration by sector; contour data; m = 7 now).
- **Track D:** the two-loop plane-prescription Ward test (gravitino Pauli sector). Afterwards D takes over the two-loop CK measure question: do b-ghost reorderings and b² produce boundary terms? Your item 2 should **state** what the measure is and what must hold. Leave computing boundary terms from reorderings to D, and flag anything relevant to it.
- **Closed or paused:** tracks A and B (detector pricing; the measurement costs about 10¹⁵ worker-s); the ultra theorist; the 5D control (Fable).

## Rules
- Status labels: proved, conditional (premises listed), heuristic.
- No overclaims. Conditional predictions from M-theory or string theory are not evidence.
- Third-party PDFs: equation numbers and short fragments only; never copy PDFs into the workspace. If you need a paper you cannot fetch, say which in a NOTE, and Urs will supply it in chat.
- No helper agents.
- Write only inside `two-loop-E/`. Everything else (other tracks, `work/`, `archive/`, the public `I8/`) is read-only.
