# FINDING-004: registration history — four places where the note says less than the record, or suggests more

**Severity:** should fix (brief item 1, "Registration history … must be stated exactly. Flag any sentence that suggests more"). The theorem is not affected.

All times below are file times and in-file statements of the planned evidence (reported), read by the S3 auditor.

## (a) The registered target was −72 first; its sign changed three times before any result
**Location:** note §3.2 (`sec-target.tex` l. 11): "Before any result was read, the registered conditional target was c = +72 (Addenda 01–04 …)"; §3.3 l. 14: "A positive sign was registered before any result (Addendum 04)".
**Record:** `PREREGISTRATION-S3.md` (22 Nov 16:15Z, S3 at 2 %) registers **c = −72**; Addendum 01 (22:10Z): sign not settled (±72); Addendum 02 (23:10Z): **−72**; Addendum 03 (23 Nov 07:35Z): −72 withdrawn, sign undetermined; Addendum 04 (08:35Z, S3 at ≈30 %): **+72**. (Also summarised in `TWISTED-STATUS.md` §3.4.)
**Fix:** "The preregistration (22 Nov) gave the conditional target c = −72; its sign was revised in Addenda 01–03 and fixed at **+72** in Addendum 04 (23 Nov, 08:35Z, S3 at about 30 %), before any result was read."

## (b) The all-plus single-orientation read A₂ = X₂/4 was registered only after the first readout
**Location:** abstract ("the registered read A₂ = X₂/4"), §1.2 table, §2.3 (`sec-objects.tex` l. 22: "the verdict always uses the registered signs [reported: package README; Addendum 05]").
**Record:** `PREREGISTRATION-S3.md` item 1: "Pass or fail for **some** of the 32 sign hypotheses", for the two-orientation read N·A_R. The package README: "It does not fix the relative sign of the five shapes or of the two orientations beforehand." The shape signs (all +), the single orientation 2 and A₂ = Σ_s X_s[2]/4 are fixed in Addendum 05 (25 Nov, after the first readout, in which only the all-plus orientation-odd hypothesis passed). The note's §4 remark 1 says this correctly ("From the second prime on …"), but the abstract and §2.3 do not.
Note also: `TWISTED-STATUS-ADDENDUM-02.md` §2 ("The sign and shape hypothesis were registered") and the controller's FOLLOWUP-001 item 2 ("Addenda 01–04 registered the read, the shape signs …") are **not supported** by PREREGISTRATION-S3 and Addenda 01–04 as I read them: none of them fixes the shape signs. If there is another pre-result registration of the shape signs, the note should cite it; otherwise these two sources should not be relied on for that point.
**Fix (§2.3):** "The registered read A₂ := X₂/4 (orientation 2, all five shape signs +) was registered in Addendum 05 (25 Nov), after the first-prime readout; before any result only proportionality for some of the 32 sign hypotheses of the two-orientation read had been registered (PREREGISTRATION-S3, item 1)." In the abstract: "the read A₂ = X₂/4, registered after the first prime, …".

## (c) The p₂ prediction, like the p₃ one, was written after its run had started
**Location:** §4 (`sec-predictions.tex` l. 19): only p₃ gets "written after the p₃ run had started but before it was read out".
**Record:** `s3-run-p2/RUN-LOG.md`: benchmark from 25 Nov 14:02:37Z ("the units it finishes are kept"), full run from 14:15:03Z; `PREREGISTRATION-S3-ADDENDUM-05.md` file time 25 Nov 16:07Z (the file gives no clock time). Readout 27 Nov 00:21Z. So p₂ was also predicted after its run started and before its readout; the p₁ preregistration was likewise written after the p₁ launch (22 Nov 14:25:06Z, `s3-run/RUN-LOG.md`) at 16:15Z.
**Fix:** "Each prediction was written before the readout of its prime; those for p₁, p₂ and p₃ after the run at that prime had started, the one for p₄ before its launch."

## (d) "Two blind determinations" of the factor i: blind to each other, not to the first-prime value
**Location:** §3.3 bullet 3 (`sec-target.tex` l. 18), "[checked, two blind determinations; …]"; similarly bullet 2.
**Record:** `orientation/COMPARISON-sign.md`: at 09:17Z–10:50Z on 26 Nov the corrected loop sign gave target **−9/512**, i.e. "doubling" against the measured +9/512; the controller then wrote "The reading now hinges on one binary: the physical phase …", and the factor-i determinations (COMPARISON-pairing, 11:22Z) were commissioned and made with the S3 value known. The agents state they did not use it (reported), but they were not blind to it.
**Fix:** "[checked by two agents blind to each other's work, after the first-prime value was known and after the corrected loop sign alone had given −9/512; conditional on W1–W3]". The same qualifier ("after the first readout") for bullet 2.
