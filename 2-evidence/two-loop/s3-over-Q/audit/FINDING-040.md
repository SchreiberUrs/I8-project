# FINDING-040: the note's follow-up cost leaves out two things. Its forecast exceeds the note's own "realistic budget" by a factor of about 5 (central) to 80 (top), and the cited plan note says the first piece already looks several times dearer than forecast. Separately, that plan-note sentence is a per-piece cost statement about the blind piece

**Severity:** should fix in the body (a reader cannot reconcile "within computational reach" with the note's own yardstick). The abstract and the B1 text are approved by Urs: for him. Item 3 is for the controller and Urs.

**Location.**
- Note §1.1 ¶3 and §1.2: the direct route is "about a million times an assumed budget of order 10⁹" core-seconds. The abstract says "a realistic computing budget".
- Note §1.1 ¶6 and §7.3 (approved B1 text): "early forecasts range from about 0.1 to 22 million core-hours. Even the top of that range is about ten thousand times below the direct route". The abstract: "brings within computational reach a full test …".
- `drafts/…/s3-over-Q/FOLLOW-UP-PLAN.md` l. 27 (central forecast 1.3 million core-hours, "roughly 8–10 weeks on a 1,000-core cluster") and l. 29: "**What the first piece shows so far.** It indicates that a piece can cost several times more than this forecast assumed."

**Arithmetic (checked, S3 auditor).** One core-hour is 3,600 core-seconds.

| | core-hours | core-seconds | × the budget 10⁹ s of the note and the two-loop paper (§9.3, §7.9) |
|---|---:|---:|---:|
| low end | 1×10⁵ | 3.6×10⁸ | 0.36 |
| central | 1.3×10⁶ | 4.7×10⁹ | ≈ 5 |
| top | 2.2×10⁷ | 7.9×10¹⁰ | ≈ 80 |
| direct route (paper) | 3.1–5.0×10¹¹ | 1.1–1.8×10¹⁵ | ≈ 10⁶ |

The ratios against the direct route are as stated: top 7.9×10¹⁰ against 1.1–1.8×10¹⁵ gives 1.4–2.3×10⁴, "about ten thousand" (*checked*). And 1.3×10⁶ core-hours on 1,000 cores is 1,300 h ≈ 7.7 weeks, so "roughly 8–10 weeks" allows for less than full use of the cores (*checked*; the plan does not say so).

**Points.**
1. **Two different yardsticks.** The note prices the direct route against "an assumed budget of order 10⁹" core-seconds, and the abstract calls that budget "realistic". The follow-up is "within computational reach" only against a cluster allocation of order 10⁶–10⁷ core-hours (the plan's 1,000-core cluster), which is 10–100 times that budget. Neither the note nor the plan note says this. A reader who sets "a million times more than a realistic computing budget" against "within computational reach" will assume the follow-up fits the 10⁹ budget. Only the low end of its range does.
2. **The cited source has a caveat the note leaves out.** The note cites FOLLOW-UP-PLAN.md for the forecast, but not its l. 29: the first piece "indicates that a piece can cost several times more than this forecast assumed". The note's "early forecasts … to be revised from the measured first piece" is true, but leaves out the direction of the revision that the source already reports. With a factor of "several" (say 3–5), the central value is about 15–25 times the 10⁹ budget, and the top 200–400 times. The ratio to the direct route stays at about 10³–10⁴.
3. [line withheld: describes ongoing blind work]

**Suggested fix.**
- **Body (§1.1 ¶6 or §7.3, after the forecast; not in the B1 sentences themselves):** "For comparison with §1.2: 0.1–22 million core-hours is about 0.4–80 times the budget of order 10⁹ core-seconds assumed there; the plan assumes a cluster allocation \st{forecast; checked arithmetic}."
- **Point 2 together with point 3, a decision for Urs and the controller:** either keep plan l. 29 and add to the note "the plan note reports that the first piece indicates a higher cost per piece than forecast" (with the label *reported*), or drop l. 29 from the plan. In both cases the note and its source then agree.
- **Abstract (Urs):** "within computational reach" could become "within reach of a cluster computation".
