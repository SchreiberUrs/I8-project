# FINDING-020: "consistent with the twisted theory computing these terms" is stated "granting all four" conditions, which include π3 itself

**Severity:** should fix (FOLLOWUP-001 item 2: "watch 'consistent with'"). The abstract sentence (v4) is approved and can stay; it is the body that must say which assumptions it means.

**Location.**
- `src/sec-scope.tex` l. 14 (§7.2, after the list): "Granting all four, the result is consistent with the twisted model computing the physical two-loop terms; it does not test that identification (π₃) apart from the target value [conditional]."
- `src/sec-intro.tex` l. 12 (§1.1): "Under the stated premises, the result is consistent with the twisted theory computing these terms of the physical theory … [conditional: §7]".
- Abstract (v4): "Under stated assumptions, this is consistent with semi-topologically twisted eleven-dimensional supergravity computing these physical terms …".

**What is wrong.** Item 2 of the list in §7.2 is "the premises π₀–π₃", and π₃ is "the two-loop obstruction class of the matched physical scheme is transported to that of the twisted model", i.e. that the twisted model computes the physical two-loop term. "Granting all four, the result is consistent with the twisted model computing the physical two-loop terms" therefore grants what it then calls consistent: under π₃ the statement is true by assumption, whatever 9/512 had been. The second half of the sentence ("it does not test that identification (π₃) apart from the target value") contradicts the first, since π₃ was just granted. §1.1 has the same structure ("under the stated premises" = §7, which includes π₃).

The non-circular statement, which the record supports, is: granting π₀–π₂, Hypothesis 7, the physical measure and CPY's α (but **not** π₃), the twisted value equals the value that the physical reading requires; this is consistent with π₃ and is the only test of π₃ in this result. Granting π₃ as well, the result is a necessary condition for cancellation that is met (two-loop paper §9.5).

**Suggested fix.**
- §7.2: "Granting items 1, 3 and 4 and π₀–π₂, the agreement of the twisted value with the target is consistent with π₃, that is, with the twisted model computing the physical two-loop terms; it is the only test of π₃ in this result, and a weak one, since only one number is compared \st{conditional}. Granting π₃ as well, the result is a necessary condition for cancellation that is met \st{conditional: \cite[§9.5]{I8TwoLoop}}."
- §1.1: "Granting the other premises of §7, the result is consistent with the twisted theory computing these terms of the physical theory (this is not assumed in that comparison) …".
- That makes "Under stated assumptions" in the abstract refer to a definite, non-circular set.
