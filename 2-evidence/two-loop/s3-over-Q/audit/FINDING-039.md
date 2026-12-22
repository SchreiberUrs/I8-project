# FINDING-039: the non-circular premise set (FINDING-020 fix) grants Hypothesis 7(b), which the record counts under π₃; §1.1 then says the twisted–physical identification "is not assumed in this comparison"

**Severity:** minor. The fix of 020 is correct in substance: the comparison is no longer circular, because granting the link term's prescription does not fix the value of the main term. Two sentences are not exact.

**Location.**
- `src/sec-scope.tex` l. 14 (§7.2): "Granting items 1, 3 and 4 and π₀–π₂, but not π₃, the agreement … is consistent with π₃ …".
- `src/sec-intro.tex` l. 12 (§1.1 ¶5): "Granting the other premises of §7.2 (but not the identification of the twisted with the physical two-loop terms, which is not assumed in this comparison) …".
- `src/sec-scope.tex` l. 11 (item 3(b)): "The identification of that prescription with the physical one, including any finite relative term from the independently prescribed marked product".

**Record (read by the S3 auditor; reported).** `work/twisted/shared/TWISTED-STATUS.md` (planned) puts the link term inside π₃:
- §1.3, table of premises, row π₃: "The two-loop class is transported from the physical scheme to the twisted one | parts *proved* and *checked*; **the link term is *open*** (§2.4, §2.5)";
- §2.4 is headed "(premises π2 and π3)" and lists "the link term" and "the link ledger" among its items;
- §4 l. 203 lists "the link correction N·r(K₂,link) … open" among the conditions.

FOLLOWUP-005 told the writer: "Do not assign it to π3 unless the record you can see does so". The record does. The writer's handoff (row ALERT-003) notes this and keeps Hypothesis 7 as a separate item. That is a reasonable editorial choice, but the text should then say how the two overlap.

**What is inexact.**
1. §1.1: item 3(b) *is* an identification of a twisted-side prescription with the physical one, for the link term. So "the identification of the twisted with the physical two-loop terms … is not assumed" holds for the main term only.
2. §7.2: "but not π₃". In the record's sense of π₃, which includes the link term, part of π₃ is granted through item 3. The note's own definition of π₃ in item 2 ("the two-loop obstruction class of the matched physical scheme is transported to that of the twisted model") does not say whether it includes the link term.

**Suggested fix.**
- §7.2 item 2 or 3: one sentence, "In the twisted status record, Hypothesis 7 is listed under π₃ (TWISTED-STATUS §1.3); this note states it separately, and π₃ below means the transport of the remaining two-loop class."
- §1.1: "(but not π₃, the identification of the twisted with the physical two-loop class; only the link term's prescription, item 3(b), is granted)".
