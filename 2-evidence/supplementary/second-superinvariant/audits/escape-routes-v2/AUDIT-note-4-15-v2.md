# Audit of the sealed v2 note on Soueres--Tsimpis (4.15)

**Checked -- verdict.** The mathematics and the new superspace section pass. The controller's two corrected readings are accurately reflected in Section 5. I recommend one small abstract change for Urs before publication: name the literal expression (4.15) when returning from a nonzero natural completion to the vanishing body density. I also recommend one sentence distinguishing the input of electric closure from local compositeness in Section 2. Neither finding changes the body current, the BV result or the conclusion that the candidate supplies no second ordinary local coupling. Final approval of the proposed abstract rests with Urs.

**Checked -- sealed specimen.** I matched all three entries of invariant-check/outbox/COMMIT-note-4-15-v2.txt before auditing. SHA-256 values are relative to invariant-check/.

~~~text
d25f3223591df7c0a1bb148e86f0df1d465c7db01977a123ca10c85c40cfa06a  note/note-4-15-v2.tex
3ba3cf1100c7358731415a1c74b57768bed15f8f2338860c957e44e6a863c7c9  note/note-4-15-v2.pdf
7a9e50a220830672df2dcb6ac7d3db946773adc38b614279398271f486d9a578  outbox/CHANGES-v2.md
~~~

## Superspace, component theory and signs

**Proved -- p. 4, Section 5.** In the displayed ordering \(d(mC)=dm\,C-mF\) and \(E_1=dm+Fg-X\). Equation (4) of the note therefore has the correct signs in \(L_8-2L=d(mC)-CE_1\). At \(E_1=0\) this establishes proportionality modulo a derivative of the two displayed forms. It proves no nonvanishing assertion. In the component quotient the explicit characteristic monomial in \(-CE_1\) is \(+CX\); the note explicitly limits what follows about a BV class.

**Checked -- pp. 4-5.** Section 5 specifies the distinct classical coefficient algebra, the unit-source branch, the comparison through vector degree two, \(m_{0,7}=0\), and \(S_*=(B+d(Cm_{\rm lo}))/2\). The comparison uses only low magnetic equations. The other closed completions differ by an exact form by the algebraic vanishing above two vector legs, and the release supplies nonvanishing of \([B]\). With a retraction, a supplied lifted closed \(g\) and a stationary body primitive, the stated odd radial homotopy indeed supplies the chart primitive of the *literal* lifted \(L\). The text keeps these data distinct. It does not assert that the literal body has a nonzero quartet or that the two displayed expressions are nonzero just because they are proportional. The separately audited fixed-field tests for (4.8) and the coefficient of (4.32) have correctly been left out. [ST, (4.5), (4.8), (4.15), (4.29)](https://arxiv.org/pdf/1612.02021v2#page=14) [Brandt, Lemma 11.1](https://arxiv.org/pdf/1303.6211#page=24)

## Abstract and authorization

**Checked.** I compared the TeX abstract with the controller's verbatim text in invariant-check/inbox/FOLLOWUP-003.md and the three additions in FOLLOWUP-005.md, then applied the two rows under “Needs Urs's approval”. These account for the wording differences. Paragraph 2 is preserved. The two initial additions in paragraph 1 are preserved. The proposed replacement of the causal sentence distinguishes the lifted equality from the separate completion theorem. The proposed scope paragraph defines the superspace comparison and retains all requested exclusions. Character differences are mathematical and typographic typesetting, including \(R^4,C\wedge I_8\). FOLLOWUP-006.md authorizes a **proposal** with that reporting requirement. The seal provides no evidence of final human approval of the two rows or the additional clarity edit proposed here.

**Checked.** FINDING-v2-001.md gives the exact location and proposed replacement for the ambiguous “its body density”. FINDING-v2-002.md explains the distinct role of the body potential and the electric Bianchi identity in the closure hypothesis. These are separate issues.

## Reconciliation with the two v1 audits

| Previous finding | Disposition verified in v2 |
|---|---|
| Opus 001 (major) | **Checked -- resolved.** Section 2 proves the required translation-invariant, graded vanishing at positive arity using the length-at-most-four resolution over total momentum. The four-form degree uses \(\operatorname{Tor}_7\). Section 3 iterates with the full nonlinear derivative. BBH is the bosonic model and its coordinate-dependence qualification is correctly limited. |
| Opus 002 | **Checked -- handled as directed.** The abstract separates the density and proper lifts, conditions the quartet test and lists the global and other scope exclusions. The claim identifier, quantifier, formal category and proof-status labels are addressed in the body or explicitly deferred in CHANGES. The new antecedent issue is recorded separately. |
| Opus 003 | **Checked -- resolved.** Imports are labelled Reported in Section 2. Section 4 separates provenance, tree vanishing and conditional injectivity. Section 5 returns to the proved result. |
| Opus 004 | **Checked -- resolved.** Section 1 supplies the first-order existence context, statuses and magnetic-sign qualification. Section 4 uses the quartet and classification; Section 5 uses anomaly nonvanishing. The uniform component argument is distinguished from the chosen calibrated completion. |
| Opus 005 | **Checked -- resolved.** The body-potential convention follows ST (3.4), the Hodge relation appears in (2.6) and after (3.7), and the paragraph following (4.15) gives the quantum caveat. ST (3.1)-(3.3) supports the curved body pullback with its gravitino terms. |
| Opus 006 | **Checked -- resolved.** Section 1 uses \(\ell^6\) directly, so the symbol for ST's algebraic torsion operator is free of conflict. |
| Opus 007 | **Checked -- resolved.** Section 1 distinguishes the authors' counting argument from ordinary field-redefinition equivalence. Footnote 6 on printed p. 12 genuinely discusses the five-derivative case, local removability and the flux-quantization qualification. The present note confines its ordinary conclusion to a local chart. |
| Opus 008 | **Checked -- resolved.** Section 4 names the regular bosonic representative \(M_b=\star F_b\), explains Euler-equivalent representatives and includes classical exchange trees. |
| Opus 009 | **Checked -- resolved.** The source has no forced page breaks, the date and author are correct, and the fixed-\(C_b\) illustration in Section 3 matches the supplementary release discussion of (4.15). |
| Escape-routes F-001 | **Checked -- resolved.** Equation pointers, primary-source interpretation and quantum qualification pass, as detailed under Opus 005 and 007. |
| Escape-routes F-002 | **Checked -- retained and strengthened.** The ordinary arity construction and graded Page identity \(j^*(Z-K)=d_H(aH)+aE+RH\) retain the correct sign. Positive-antifield elimination is conditional on a proper ordinary lift and uses the stated resolution. The direct Tor calculation supplies the fermionic, translation-independent step. |
| Escape-routes F-003 | **Checked -- resolved as requested for v1.** Paragraph 2 says that the density is a divergence and that every proper lift has zero class. Section 4 separates the pure-graviton detector from its classification input. The transition into that paragraph changed in v2, giving FINDING-v2-001. |

**Checked -- source precision.** BBH Section 6.1 makes the bosonic assumption and the closing remark in Section 6.4.1 distinguishes the characteristic-cohomology statement from the statement for the Koszul--Tate groups. The release's T1 gives the direct total-momentum argument immediately after the jet-split calculation. This is also the precise justification for the shorthand “BBH characteristic-cohomology argument” in our earlier superspace memo. The component conclusion uses the direct graded computation with the released kinetic resolutions. [BBH, Theorem 6.4 and closing remark](https://arxiv.org/pdf/hep-th/0002245v3#page=44) [ST, (3.4)-(3.7) and footnote 6](https://arxiv.org/pdf/1612.02021v2#page=13)

**Checked -- verification limits.** I read the complete TeX and inspected all five rasterized A4 pages. The equations, indices, signs, references, headings and page transitions are readable. No clipped equation, missing glyph or unresolved reference was visible. Both unchanged graded-form scripts passed in a separate read-only replay, eight and seven checks respectively. The release's large kinetic, cohomology and amplitude certificates were used as cited inputs. They were not independently rebuilt in this quiet-period audit.
