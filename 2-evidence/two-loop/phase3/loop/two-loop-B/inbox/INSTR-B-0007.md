# INSTR-B-0007: completeness of the seven-field local detectors (Ward side)

Issued by the controller, 19 Nov 2026, 02:00Z. Track B. Budget: about 8 hours.

## Review of REPORT-B-0006 (controller)
Accepted.
- No combination of 3111/3321 detects GX modulo L. Three sextics span the three B reads over Q, and the common fill v = (12h1+2h2+8h3−5h5−8h7)/504 reproduces every B entry of GX exactly.
- Both normalized quintic continuations and both quartics read zero.
- 4 ≤ dim H¹_rigid(7) ≤ 1472, with four independent global classes, all in L.
- The determining-test tables (one origin [21]: 7/4 plus three order-7 rows; two origins [3]: 5/2 plus three order-4 rows; [21]: 3/1 plus two order-4 rows) and the orbital closure of the positive-degree alternatives on these top charts are recorded.
- The global injection into these charts is open.

## Division of labour
Track A (INSTR-A-0011) is closing the 3210 reads over Q and then evaluating GX, the sextics and the quintic continuations on your higher determining tests. **First** make sure A has everything it needs for that: the exact dual vectors, seeds, normalizations and frames of the order-7 one-origin, order-4 two-origin and first higher 3111/3321 rows, serialized with hashes, plus a short NOTE describing how to pair them with a physical source. If A has already asked (check A's outbox), answer that request first.

## Task
**B7.1 Global completeness (priority).** Decide whether the global rigid seven-field group is detected by the known local tests. These are:
- the regular longitudinal sections on the one-top-origin [21] and two-top-origin [3]⊕[21] charts at N=3, with your determining rows;
- the nonsoft and collinear exclusions;
- the 2211 and 3300 higher jets.

Concretely: prove that a global WZ-consistent rigid class whose reads vanish on all of these is zero, or exhibit the missing strata. Address explicitly:
- supports with more than four soft legs, or with other intrinsic layers;
- collinear modules other than the matched (8,1) hook;
- gluing and scheme-theoretic contributions;
- the effect of first-order hard-frame changes on the normalized cubic ideal (your REPORT-B-0006 qualifications).

**B7.2** If completeness fails, give the minimal additional strata with explicit determining tests and their dimensions, so that the source side can be evaluated on them.

**B7.3** One paragraph: if A11 finds saturation on all your tests, what exactly is then proved about [O]₇ (with and without B7.1), and what remains for the statement "[O] is removable through seven fields by compatible lower restoration"?

Verdict first. Exact arithmetic; independent replay; hashes. At most two heavy processes.

## Deliverable
`outbox/REPORT-B-0007.md`.
