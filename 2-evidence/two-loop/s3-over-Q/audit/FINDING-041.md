# FINDING-041: the link term is called "one further two-loop contribution" and then said to have a "two-loop part" and a "one-loop part"

**Severity:** minor (clarity of approved text; for Urs).

**Location.**
- Note §1.1 ¶6 and §7.3 (approved B1 text): "This test assumes that one further two-loop contribution, the link term, vanishes on the detector (Hypothesis 7)", followed by (FOLLOWUP-005) "the test no longer rests on the two-loop part of Hypothesis 7".
- §7.2 item 3(a): "Its two-loop part is what the planned follow-up computes; its one-loop part was checked separately".
- FOLLOW-UP-PLAN.md l. 7: "The link term is one further two-loop contribution, between the twisted model and the physical theory", and l. 9: "evaluates the two-loop part of that term … The one-loop part was checked separately."
- The term list in §1.2 says "computing its two-loop part is the planned follow-up".

**What is unclear.** A reader takes "a two-loop contribution" to mean a sum of two-loop diagrams. Two sentences later the same term has a one-loop part. Read as one text, the passage contradicts itself.

The record (reported) suggests the intended meaning: "two-loop" means the *order* ħ² of the class, and k = N·r(K₂,link) collects every family of that order. `TWISTED-STATUS.md` §2.4 lists among the transfer checks "a one-loop physical cut, a marked metric contact and a primitive two-loop sunset (zero on all 262 rows)", and FOLLOWUP-005 calls the computed part "the transported strict CJS two-loop nine-leg local term". So the "one-loop part" is presumably an order-ħ² contribution built from one-loop pieces. The note does not say so, and "between the twisted model and the physical theory" (plan l. 7) is vague as well.

Separately, "the one-loop part was checked separately" is labelled "reported, not in this release" in §7.2 and in the plan. A reader cannot tell what was checked, by whom, or with what result. Since it bears on Hypothesis 7(a), one clause would help (for example "checked to vanish on the detector", if that is what the record says). I cannot verify it: the check is not in the release, and its record may be in an area I do not open.

**Suggested fix (for Urs, since the B1 text and the plan note are approved).** Add once, at the first use: "the link term, a further contribution at two-loop order ħ² (it has genuinely two-loop pieces and pieces built from one-loop ones)". In §7.2 item 3(a), say what the one-loop check found, and where it is recorded.
