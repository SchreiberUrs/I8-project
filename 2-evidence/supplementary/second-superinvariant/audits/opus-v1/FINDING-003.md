# FINDING-003 · Labels do not match the status of the statements

**Severity: minor.**

**Locations and issues.**
1. p. 2, §2 first paragraph, labelled *Checked*. It contains "The release identifies this quotient with the classical superspace stationary algebra, including fermionic coefficients [3]". The note did not check this; it imports the release claim O2-classical-isomorphism (status *audited*). The claim statement matches the paraphrase [checked].
2. p. 2, "*Checked input*" is not in the project vocabulary (proved / checked / reported / forecast / heuristic / conditional / open). Its content (exactness of the kinetic resolutions on the four-plane, regularity of seven momenta, KT lifting) rests on the release audit T1 and its certificate `cauchy-four-plane.json`, which the note does not re-run.
3. p. 4, §4 first paragraph, labelled *Checked*, opens with provenance ("The I8 escape-routes agent supplied this separate test …"). That is *reported*. The mathematics that follows is fine.
4. p. 4, §4 *Conditional* paragraph. "The two proofs identify the same component image from different data" calls a conditional argument a proof. The final sentence ("The independence asserted … does not survive passage to ordinary local BV equivalence") is the note's *proved* conclusion from §3 but sits inside the conditional paragraph.

**Evidence.** Note text; `I8/2-evidence/CLAIMS.yaml` status vocabulary and O2-classical-isomorphism; `I8/2-evidence/audits/AUDIT-torsion-class.md` T1, lines 164–167 [checked].

**Proposed fix.**
1. Split the §2 paragraph: "*Checked.* Work on …" up to the definition of j^*, then "*Reported (release claim O2-classical-isomorphism, audited).* The release identifies …".
2. "*Checked input*" → "*Reported input (release audit T1, certificate cauchy-four-plane.json)*", or state what the note re-derived.
3. §4 opening → "*Reported.* The I8 escape-routes agent supplied …", then "*Proved.* Set C_b = ψ = 0 …".
4. "The two proofs" → "The two arguments". Move the last sentence into a closing paragraph labelled *Proved (by §3)*.
