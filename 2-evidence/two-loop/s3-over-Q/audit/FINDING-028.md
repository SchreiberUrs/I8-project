# FINDING-028: the bird's-eye part says only the *value* was fixed after the first run; the relative signs of the five graph shapes were also chosen then

**Severity:** minor for the body. The abstract's corresponding sentence is Urs's to decide.

**Location.** `src/sec-intro.tex` l. 12 (§1.1 ¶5): "That value was worked out only after the first of four separate exact runs … had been read; the value expected before any result had to be revised, and the other three runs matched values written down before they were read". Abstract (v4), sentences 14–15.

**Record (read by the S3 auditor).**
- `PREREGISTRATION-S3.md` item 1 registers only "pass or fail for some of the 32 sign hypotheses".
- The package README: "It does not fix the relative sign of the five shapes or of the two orientations beforehand."
- At p₁ the 16 orientation-even hypotheses passed emptily, and of the 16 orientation-odd ones only the all-plus assignment passed (`TWISTED-STATUS-ADDENDUM-02.md` §1; `readout_diag-B6.txt`).
- `PREREGISTRATION-S3-ADDENDUM-05.md` (25 Nov, after the first readout): "Fix all five shape signs +, in order 166, 256, 346, 355, 445. Read A₂ = Σ_s X_s[2]/4."

So the combination that the result is about was selected after the first run, as the one sign assignment of sixteen that passed. The note says this in §2.3 and §4 (remark 1). The bird's-eye paragraph mentions only the value, so a reader of §1.1 (or of the abstract) will take everything else to have been fixed in advance.

The selection does not weaken the result much: a wrong assignment passes 31 conditions modulo a prime of 2²⁶ only with probability about p⁻³¹ (heuristic), and the signs were fixed before p₂–p₄. It is part of the registration history all the same, and the brief asks that this history be stated exactly in every place.

**Suggested fix (§1.1).** "… That value, and the relative signs of the five graph shapes (the one assignment of sixteen that passed), were fixed only after the first of four separate exact runs …; the other three runs matched values written down before they were read \st{reported: §2.3, §4}."
