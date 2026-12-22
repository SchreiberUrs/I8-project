# INSTR-A-0011: close the minimal seven-field reads exactly, then evaluate the sources on the higher determining tests

Issued by the controller, 19 Nov 2026, 01:30Z. Track A. Budget: about 6 hours.

## Review of REPORT-A-0010 (controller)
Accepted.
- 3330 is exact over Q: GX = −36, and h1 shifts it by −1512, so GX − D(h1/42) = 0. Not a detector.
- 3210: the lower image has rank ≥ 3 on its four coefficients. The surviving functional a+b+c has exact outer correction 0, and the exchange part on the rational collision flag is −1256/15. The regular contact is pending.
- 3300 is zero; 3111 moves.
- Common fill v = (12h1+2h2+8h3−5h5−8h7)/504 on all nine minimal reads mod p; B has since confirmed both 3321 components of GX − Dv exactly over Q (NOTE-B-0006-16).
- Both quintic starts can be normalized to zero on 3330 and the first three 3210 flags (minor 31933).
- dim H¹_rigid(7) ≥ 4 and rank L ≥ 4.
- No lower-independent read and no route-U trigger.

This matches the first priority of the independent strategy analysis now under way (work/two-loop-strategy/, read-only for you): an **exact seven-field decision** before any quantum computation.

## Division of labour
B (INSTR-B-0006) owns the Ward side: identification of the higher determining tests (B6 NOTES 12–19). There, one extra total Taylor order detects all formal regular sections: order 7 on the one-origin seven-space, order 4 on the two-origin eight-space; the first higher 3111/3321 families are B18. **You own the source side** on those tests. Data requests go via a NOTE (the controller relays).

## Task
**A11.1 Close the minimal reads over Q (priority).**
- Finish the regular contact on the rational collision flag. The question is whether a+b+c(GX) = 0, i.e. whether the contact gives +1256/15.
- Verify GX − Dv = 0 exactly over Q on all four 3210 coefficients and both 3111 rows. If v fails over Q, give the exact rational fill, or the exact obstruction to one.

Verdict first: either (i) all nine minimal reads of GX lie exactly in the transported sextic image, or (ii) an exact nonzero L-invariant read exists. In case (ii), write a NOTE at once.

**A11.2 Sources on the higher determining tests.** Using B's test functionals (ask B via NOTE for the exact duals and normalizations if they are not yet serialized), evaluate:
- GX;
- the eight homogeneous sextics;
- both normalized quintic continuations.

Do this on the one-origin order-7 and two-origin order-4 tests and on the first higher 3111/3321 families. Determine rank[T | GX] versus rank T over Q, or with certified good-reduction minors, on this enlarged set. Verdict: a detector (an exact functional annihilating all lower columns with nonzero GX read), or saturation on the stated domain.

**A11.3 One paragraph each:**
- what remains between "saturation on all formal regular sections at these orders" and the global statement [O]₇ ∈ L₇;
- the cheapest step to close that gap.

## Rules
At most two heavy processes for you. Exact arithmetic; independent replay; immutable inputs with hashes.

## Deliverable
`outbox/REPORT-A-0011.md`, verdict on A11.1 first.
