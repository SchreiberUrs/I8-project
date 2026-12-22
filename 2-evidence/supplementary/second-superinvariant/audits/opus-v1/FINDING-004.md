# FINDING-004 · Release claims cited but not used in the text

**Severity: minor.**

**Location.** Bibliography item [3] (p. 4): "claims O1-first-order, O2-classical-isomorphism, O2-superspace and O3-classification. First-order quartet in 1-papers/src/order-two/appendices/first-order.tex."

**What is wrong.** [3] is cited twice in the text: §2 (identification of the stationary quotient = O2-classical-isomorphism) and §4 (O3-classification). No sentence says what O1-first-order, O2-superspace or the first-order quartet are used for. If they are meant to show that a first-order Bianchi solution exists, so that (4.15) is not vacuous, three things should be said:
- O1-first-order has status *proved* ("independent audit pending"), not *audited*.
- The release's sign convention is dG_7 = +½G_4G_4 + βI_8, opposite to Souères–Tsimpis's dG_7 + ½G_4G_4 = ℓ^6 X_8 (4.3). The note rightly uses the paper's signs.
- The note's argument does not need existence; it applies to any such solution (FINDING-002, item 5).

**Evidence.** `I8/2-evidence/CLAIMS.yaml`, lines 13–21 (O1-first-order: status proved, audits []), 65–80 (O2-classical-isomorphism, O2-superspace: audited) [checked]. Hashes of all cited release files equal those recorded in `invariant-check/checks/release-sha256.txt` [checked]. The cited order-three anchors are correct: main.tex "Standing assumptions"; length.tex "Low weights in ordinary BV theory" (one line at r=6; independent starts at 5, 6 and ≥7 points excluded); classification.tex final subsection "Aligning the ordinary actions and their antifields" (antifield induction) [checked].

**Proposed fix.** Either drop O1-first-order, O2-superspace and the quartet from [3], or add one sentence in §1:

> *Reported.* The release constructs such a first-order solution (claims O2-superspace, audited, and O1-first-order, proved, audit pending; release sign convention opposite to (4.3)). The argument below does not depend on that choice.
