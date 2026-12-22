# Claude's reading of D8 and D9 (17 Nov 2026, ~08:00Z)

## Overall
The logic is coherent. D8 uses a standard Ward-identity trick. The tester C(sr,a) = s·x∧u∧w with x = p_0 − sr turns into a pure-gauge wave p_0∧u∧w plus −s²·r∧u∧w; similarly for the gravitino. This evaluates the low jets without knowing the regular seven-wave contact, and p_0 = x + sr is null because x ∈ Ann(r) and L, L* are isotropic. D9 extracts the s^{-1} coefficient of the ten-wave Ward identity along a physical line on which every proper mass is proportional to s, and reduces it to simple residues (2,004 order assignments → 45 classical + 210 mixed). I found no error. The conclusion rests on a small number of imported lemmas and one domain statement.

## Load-bearing inputs, in my order of risk
1. **Upper-domain completeness (D9 §4 end, §6).** Unrestricted, the classical covector is nonzero on 779 of 787 local coordinates. The zero on the physical T_3 relies entirely on T_3 lying in the span of the ten four-plane coordinates, the strict-flux variation and the 419 relative contacts (D2/D4, "established in model"). This is the step to test hardest: see the addendum to the brief (random positive conserved Ward-compatible nine-leg tensors).
2. **Dual independence** (Nov 9 150522Z/150754Z/151024Z: "the summed daughter ceiling is one too low for a residue in this component"). D8 evaluates at v_0 = x ≠ 0 and transfers to the conserving soft question only through this lemma.
3. **Daughter weight ceilings** (3k − 7, the even-k parity loss, odd dual degrees summing to zero). They eliminate all 3|7 and 5|5 cuts and 1,749 of the 2,004 order assignments. An off-by-one here would add omitted terms.
4. **Single-leg positivity criterion.** Are the constant form, constant vector and traceless-linear vector jets the complete list whose vanishing gives positivity at seven and nine legs?
5. **The two-variable residue argument (D9 §1).** That the s^{-1} coefficient at t = 0 equals the t^0 part of the sum of simple residues needs the polynomial part to be regular in t, and it needs the two zero-slope pairs {0,1}, {2,3} and the five coincident hyperplane pairs to be handled by generic-then-specialize. D9 §3 says this is done via a nearby generic slice. Check that the specialization really is of polynomial tensors.

## Physics remarks
- The test lives near a totally degenerate kinematic point: all longitudinal momenta lie in an isotropic five-plane, so every Mandelstam invariant vanishes at s = t = 0. The obstruction is a statement about a Laurent coefficient of the Ward identity there. That is legitimate for a polynomial or rational identity, but it is worth stating explicitly in the theorem, since a reader will ask why such kinematics constrain the theory.
- D8 needs the full local supersymmetry Ward identity, hence the actual order-two action (fine, it exists) and the hypothetical order-three action (fine, this is a proof by contradiction).
