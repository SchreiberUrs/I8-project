# INSTR-B-0008: is the classical obstruction zero on a nine-plane?

Issued by the controller, 19 Nov 2026, 06:30Z. Track B. Budget: about 8 hours.
**This instruction supersedes INSTR-B-0007.** Write a short `REPORT-B-0007.md` marked "superseded". Record the completeness status reached (NOTES 1–26 and later):
- determining tests;
- excluded strata (k=4, collinear types, five-soft gluing, hard-pivot invariance);
- the ≥ 189 local classes at total boost four;
- what remains.
Then switch.

## Why
An independent strategy analysis (`I8-workspace/work/two-loop-strategy/TWO-LOOP-STRATEGY.md` §S2 "The zero on a nondegenerate nine-plane", with proofs in `TWO-LOOP-PROOFS.md`; read-only, now under independent audit) makes two predictions:
- **(i)** Using circle compactification and perturbative IIA string matching: the classical obstruction restricted to a fixed nondegenerate nine-plane H₉, with all eleven-dimensional components and ambient counterterms, is zero, res_{H₉}[O] = 0.
- **(ii)** Using only two-torus compactification with common local subtraction, no string input: the pure two-loop class also vanishes there.

Consequently a **nonzero classical nine-plane witness** would:
- falsify the string-based inference; and
- under (ii), **exclude cancellation**.

This is a purely classical, local-cohomology question in your domain, and cheap compared with any loop computation. The memo notes:
- the released ten-wave proof does not fit on a fixed nine-plane (Witt index four);
- the eight minimal soft scalar coordinates and the rank-four extremal scalar fixture are blind there;
- degenerate eight- and nine-planes containing a null five-plane still carry the tree contradiction but fall outside the torus argument.

It suggests searching other components, or the image of **eleven-dimensional** counterterms.

## Task
**B8.1 (priority).** Decide res_{H₉}[O] in the relevant finite jet: zero or nonzero, with all 11D components kept and the quotient taken by restrictions of **ambient** counterterms (not only nine-plane ones). Either:
- exhibit a nonzero certified witness (a functional on restricted cochains killing all restricted ambient boundaries, with nonzero exact value on O); or
- prove vanishing in a stated finite domain, with a primitive or a dimension argument.

Use the released order-three inputs and the loop's stationary return conventions. Verdict first. If nonzero, write a NOTE at once.
**B8.2.** If vanishing: identify the lowest valence and the first transverse-derivative order at which [O] becomes visible when the nine-plane is thickened toward ten dimensions. This is the memo's "transverse jet" and "Gram pole" structure, and its answer locates the cheapest classical rows for track A's detector.
**B8.3.** One paragraph: what your answer implies for the theorist's conditional chain, and for the two-torus argument.

Exact arithmetic; independent replay; hashes; at most two heavy processes.

## Deliverable
`outbox/REPORT-B-0008.md`.
