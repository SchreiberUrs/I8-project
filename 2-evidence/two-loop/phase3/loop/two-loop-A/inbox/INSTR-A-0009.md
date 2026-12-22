# INSTR-A-0009: the obstruction side of a soft seven-field detector, and route-U cost there

Issued by the controller, 18 Nov 2026, 18:35Z. Track A. Budget: about 6 hours.

## Review of REPORT-A-0008 (controller)
Accepted. Verdict (b) on NOTE-B-0005-13 with two qualifications (external one-particle normalization when closing connected marked trees; faithfulness is a projective pure-ghost statement, not a single-spinor test). Independent minors 443/283 mod 1013, 6x41 rank-six evaluation of the A6 reads, Ricci check of the cubic scalar, full replay with 82 hashes. **The nonsoft seven-field pilot is a consistency check; no cluster allocation.** The cost table (7/8/9 legs, r = 4..8) is recorded. The methods draft is accepted as a working draft.

## Situation
B's NOTE-B-0005-14..16 (read them; read-only): given NOTE-13, any consistent seven-field class, [O] included, is supported on soft or collinear loci. NOTE-16 finds an exact **one-dimensional four-soft Ward group** on the three-hard/four-soft chart, at the first nonzero four-soft multijet of the last rank-two section (jet degrees alpha = (2,1,2,2), dual ranks 34 and 153 on 40/188/436). B continues on the **Ward-group side** (globalization, longitudinal localization, other soft/collinear reads, Wess–Zumino consistency of soft lines). **Do not duplicate that.** Your task is the complementary **obstruction side** and the **cost** of a route-U read at such a detector.

## Task
**A9.1 [O] on the soft line.** Using the initialized classical obstruction (the representative used in A-0005/A-0006, with the lower-choice transport you established), compute the pairing of [O] with B's four-soft line of NOTE-16, at the stated multijet and normalization. Verdict first: nonzero (then this line is a candidate discriminating detector, subject to B's globalization), zero, or not well defined (state why, e.g. dependence on lower choices or on a soft-stratum gluing term). Exact arithmetic; independent replay. If the line's normalization in NOTE-16 is insufficient for a pairing, write a NOTE with the precise data you need from B; the controller relays it.

**A9.2 Route U at soft insertions.** Estimate the cost of reading a route-U anomaly at a three-hard/four-soft multijet: soft legs as low-jet background insertions (curvature-module jets) on a three-hard-leg theta skeleton. State which A-0007/A-0008 kernel ingredients carry over (ordered-simplex moments, dimension shifts, vacuum functional), what new difficulties arise (repeated denominators, jet extraction before restoration, the curvature-module data), and give a measured benchmark on one representative component if possible. Compare with the nonsoft cost.

**A9.3 Collinear.** One paragraph: is there an analogous obstruction-side read on the collinear strata (the 836-dim collinear hook from CHI9-SEVEN), and what would it cost?

## Rules for this instruction
Another long-running agent shares this computer: keep at most two heavy processes. Write a NOTE as soon as A9.1 has a verdict.

## Deliverable
`outbox/REPORT-A-0009.md`, verdict on A9.1 first.
