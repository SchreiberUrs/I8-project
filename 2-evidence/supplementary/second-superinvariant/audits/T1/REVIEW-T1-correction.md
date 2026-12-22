# Review of the proposed T1 correction

**Checked — verdict: revise before approval.** The base and all five old strings match. The CJS component primitive and the degree-four vanishing survive. The proposed correction misses the explicit translation-independent quotient in BBH §6.2, Eq. (6.16) and its following remark. Combined with the Koszul–Tate part of Theorem 6.4, that quotient proves that constants exhaust the translation-independent characteristic cohomology **in the vanishing range and under the paper's hypotheses**. The last remark of §6.4.1 alone names the constants without proving exhaustiveness there. Keep the direct graded Tor argument as the CJS proof. The final section gives paste-ready edits; no public file was modified.

## 1. Base file and exact anchors

**Checked.** The SHA-256 of the bytes of I8/2-evidence/audits/AUDIT-torsion-class.md is 722b8a5e6e8f86bedc5ebd22514b0c13fd3bb28e3fa00d0b9ecf29b9eccf69ab, exactly the proposal's base. I parsed the proposal's five old strings and searched the base bytes in UTF-8. S0, S6, S7 and S12 each occur once on line 171. The complete input-table row occurs once on line 281. The proposed new paragraph belongs directly after the existing line 171. There is an additional attribution on line 167.

## 2. What BBH actually establish

**Checked — wording.** The brief quotations below reproduce the source words. The formula reproduces the mathematical statement. The links open the original pages containing each full passage.

- **Checked, §6.1, printed p. 36.** BBH assume “the fields are all bosonic” to simplify their formulas. The very next sentence says inclusion of fermionic fields changes the signs in the formulas. This is a convention for exposition, not a claim that fermions invalidate the result. [BBH §6.1](https://arxiv.org/pdf/hep-th/0002245v3#page=37)
- **Checked, Theorem 6.4, printed p. 42.** For Cauchy order \(q\), “the characteristic cohomology is trivial” in positive degrees through \(n-q-1\). Their displayed equation is \(H^p_0(d\mid\delta)=\delta^p_0\mathbb R\) for \(p<n-q\). The other formulation is \(H^n_k(\delta\mid d)=0\) for \(k>q\), leaving \(k\le q\) as the possible nonzero groups. [BBH Theorem 6.4](https://arxiv.org/pdf/hep-th/0002245v3#page=43)
- **Checked, closing remark of §6.4.1, printed p. 43.** The Koszul–Tate result holds “with or without an explicit coordinate dependence”. The characteristic-cohomology formula as displayed holds “only in the space of x-dependent forms”. On removing explicit \(x\), constant differential forms give additional classes and survive use of the equations of motion. These are the three assertions in the remark. [BBH closing remark](https://arxiv.org/pdf/hep-th/0002245v3#page=44)

**Proved from a second passage.** For \(0<p<n\), set \(k=n-p\). Theorem 6.2 gives the descent from \(H_k^n(\delta\mid d)\) to \(H_1^{p+1}(\delta\mid d)\). The remark after (6.16) modifies the final isomorphism when explicit \(x\) is excluded. In the translation-independent complex it gives
\[
 H_{\mathrm{char}}^p/\{\text{constant }p\text{-forms}\}
 \;\cong\;H_1^{p+1}(\delta\mid d)
 \;\cong\;H_k^n(\delta\mid d).
\]
If \(p<n-q\), then \(k>q\), so the last group vanishes by the translation-independent Koszul–Tate statement of Theorem 6.4. This proves the constants-only conclusion in that range in BBH's setting. It does not classify degrees at or above \(n-q\) or arbitrary restricted coefficient algebras. Opus correctly described the characteristic half of the closing remark. Our v2 audit correctly included the different rule for the Koszul–Tate groups. Both descriptions need the earlier descent remark to answer the exhaustiveness question. Applying this deduction to the CJS fermionic jet algebra would also require the graded comparison and the CJS hypotheses. The public T1 direct argument supplies the requisite result without that extension. [BBH Theorem 6.2, Eq. (6.16)](https://arxiv.org/pdf/hep-th/0002245v3#page=40) [BBH modification of the last isomorphism](https://arxiv.org/pdf/hep-th/0002245v3#page=41)

## 3. Accuracy of the proposed sentences

| Passage | Assessment |
|---|---|
| S0 | **Checked.** \(4<11-4\) and the direct positive-arity proof are correct. Restrict the coordinate qualification to the displayed characteristic formula. The wording about the entire theorem would wrongly omit its coordinate-independent Koszul–Tate conclusion. Mention BBH's sign convention as well. |
| S6 and the unchanged sharpness sentence | **Checked / proved.** The Page-symbol test excludes a translation-independent primitive, even modulo constants since its field-linear part is nonzero. Appealing only to a bosonic theorem with \(x\)-dependent primitives leaves a gap. The reduced isomorphism at \(p=7,k=4\) closes it on the bosonic truncation. The original upper bound survives because the full jet split was already constructed. The lower-bound comparison is given in the paste text. |
| S7 | **Checked.** The change from engineering weight to positive field arity is appropriate for this specific \(j\Delta G_4\). Constants do exist in degree four. Place the restriction on their contribution to this positive-arity flux change. |
| S12 | **Checked.** Retain both §6.1 and the §6.4.1 remark, add §6.2 and pin the source to v3. |
| Editorial paragraph | **Checked.** The first-version history, unchanged conclusion and independent-audit provenance are fair. Identify the omitted derivation and coefficient hypotheses. Saying the original suggested constants suffice, without identifying the range where BBH actually prove this, would understate the source. |
| Table row | **Checked.** The four-plane and graded Koszul descriptions are correct. Name the reduced bosonic result and the direct CJS proof in the appropriate columns. |

## 4. Other public-release occurrences

**Checked.** The following are original release text. The strongest repetitions are in the supplementary report and its component working note. The first item is also in the target audit but was omitted from the draft edits. Paths are relative to I8/.

**Checked.** `2-evidence/audits/AUDIT-torsion-class.md:167`

~~~text
This supplies the coordinate split in BBH §6.4.1. Alternatively, one can apply their free vanishing result to each first surviving arity and lift its primitive with the full \(d_H\). Weight controls the maximum jet order in either construction.
~~~

**Checked.** `2-evidence/supplementary/torsion-class/TORSION-CLASS.md:59`

~~~text
A natural superspace substitution restricts to local body field, equation and identity changes. For the potential, its four-flux change ΔG₄ is closed modulo the classical equation ideal. The ordinary local characteristic cohomology in degree four vanishes: the classical normal jet resolution has Cauchy order at most four, so the bound H_char^p = 0 for 0 < p < 11 − 4 applies. Coordinate-independent constant forms have the wrong positive weight. Consequently
~~~

**Checked.** `2-evidence/supplementary/torsion-class/TORSION-CLASS.md:65`

~~~text
The characteristic-cohomology input is Barnich–Brandt–Henneaux, [hep-th/0002245, Theorem 6.4](https://arxiv.org/abs/hep-th/0002245), including its coordinate-independent qualification. The CJS bound follows from the three-form normal resolution; the metric and gravitino blocks require no larger Cauchy order.
~~~

**Checked.** `2-evidence/supplementary/torsion-class/notes/COMPONENT-STEP.md:13`

~~~text
A natural substitution restricts to local changes of e, psi and their equation/identity resolution. For the body potential there is a small additional point: the difference of the two body four-fluxes is a local four-form closed modulo I0. In the ordinary local category its characteristic cohomology vanishes at degree four. One can see the applicable bound directly in the classical normal jet resolution: the three-form has Cauchy order at most four, and the graviton/gravitino blocks require no larger order. Thus H_char^p=0 for 0<p<11-4=7. The same bound holds in the formal nonlinear classical theory by its unchanged triangular principal jet split. Constants in the coordinate-independent version have the wrong positive weight here. Hence j Delta G4=d_H a3 modulo I0 with a finite local a3; take C -> C+beta a3 and lift to the proper resolution. Its inverse is the corresponding identity-minus-beta substitution. This step permits ordinary frame-chart representatives and does not assert that a3 is a natural superspace three-form. This distinction is exactly why T1 does not prove T3. For the characteristic-cohomology theorem see Barnich--Brandt--Henneaux, hep-th/0002245, Theorem 6.4 and the coordinate-independent qualification immediately following it.
~~~

**Checked — dependency summaries.** At both `2-evidence/CLAIMS.yaml:29` and `2-evidence/two-loop/phase3/work/audit-paper3-g3a/inputs/public/CLAIMS.yaml:29`, the exact attribution is:

~~~text
Imports the Howe–Tsimpis G_(0,4)=0 reconstruction, the Barnich–Brandt–Henneaux characteristic-cohomology bound, and existence of a flat unit-source standard law.
~~~

**Checked.** This index sentence is a dependency summary rather than a new theorem about constants. It can distinguish the graded T1 proof from the BBH comparison if the director separately requests a release-wide editorial update. The frozen snapshot has the same sentence. Four other related references are narrower: the audit brief asks whether the bound is applicable, the handoff distinguishes the two arguments, a working note refers to the component proof, and the final handoff describes an ordinary local bound. Their exact relevant text follows for disambiguation.

**Checked.** `2-evidence/supplementary/torsion-class/BRIEF-audit-torsion-class.md:30`

~~~text
- **T1:** the use of the Barnich–Brandt–Henneaux characteristic-cohomology bound (hep-th/0002245, Theorem 6.4) for jΔG₄ = d_H a₃. Is the Cauchy-order bound correct for the CJS resolution?
~~~

**Checked.** `2-evidence/supplementary/torsion-class/audit-handoffs/HANDOFF-04h.md:9`

~~~text
- The CJS resolutions stay exact on an explicit four-plane of momenta. This supplies seven regular differentiation directions for the BBH jet split. A separate labelled total-momentum resolution proves the degree-four horizontal cohomology vanishing at every positive arity. The ordinary closed Page seven-form shows that Cauchy order four is sharp.
~~~

**Checked.** `2-evidence/supplementary/torsion-class/notes/LITERATURE.md:19`

~~~text
Choose an ordinary local body primitive jg=d_H a, justified by the degree-four characteristic-cohomology argument in COMPONENT-STEP.md. There is then the exact integration-by-parts identity
~~~

**Checked.** `2-evidence/supplementary/torsion-class/handoffs/HANDOFF-FINAL.md:48`

~~~text
The T1 potential-equivalence argument explicitly uses the ordinary local characteristic-cohomology bound and does not claim a natural primitive.
~~~

**Checked — search coverage.** I searched the permitted public tree for BBH, its identifier, Theorem 6.4, Cauchy order, characteristic cohomology, positive-weight and constant-form variants. I checked textual and source entries in all 78 permitted ZIP files (15,705 member appearances), 18 distinct public PDFs including archived copies, and 35 distinct gzip payloads including text in tar archives. The 87 embedded ZIP appearances matched standalone containers by name, length and ZIP CRC. Archived copies of the target audit, supplementary report and COMPONENT-STEP.md in 2-evidence_26-11-22.zip are byte-identical to the loose files at the same paths and lines. Both archived index entries have the same quoted sentence at line 29. Results concerning constant two-forms in the twisted translation algebra, unrelated Barnich–Henneaux theorems, bibliographies and numerical data are separate subjects. Blind areas were excluded. No further instance of this particular inference was found in the material searched.

## 5. Final recommended replacement text

**Checked.** The blocks below are proposed copy only. Apply S0, S6, S7 and S12 to the unique old anchors in the controller's proposal. All intervening sentences of line 171, including the Page-form symbol test, can stand. To keep the same attribution throughout T1, also replace the final three sentences of line 167 beginning “This supplies the coordinate split”. The other public locations above are findings for separate consideration.

**Checked — line 167, final three sentences.**

~~~markdown
This supplies the coordinate split used in the Cauchy-order comparison of BBH §6.4.1. For the CJS vanishing at positive field arity, the next paragraph gives a direct free stationary calculation and lifts each primitive with the full \(d_H\). Homogeneous weight controls the jet order.
~~~

**Checked — S0, start of line 171.**

~~~markdown
In eleven dimensions \(4<11-4\). BBH give the characteristic-cohomology formula of Theorem 6.4 with explicit coordinates allowed. For translation-independent forms, their §6.2 descent modulo constant forms and the Koszul–Tate part of Theorem 6.4 give the corresponding reduced vanishing in their setting. They present the formulas with bosonic fields and explain the sign change for fermionic fields in §6.1. The preceding total-momentum calculation proves the required CJS vanishing directly at every positive field arity, including gravitino factors.
~~~

**Checked — S6, following the Page-symbol test.**

~~~markdown
The same linear test on the bosonic truncation gives a nonzero degree-seven Page class even modulo constant forms. For translation-independent forms the remark after BBH (6.16) identifies this reduced class with a nonzero class in \(H^{11}_4(\delta\mid d)\). By Theorem 6.4 and the remark closing §6.4.1 the bosonic truncation therefore has Cauchy order at least four. A parity-preserving normal jet split for the full theory restricts, on setting all odd jets to zero, to a bosonic split stable under the same total derivatives. This lower bound, together with the seven stable derivative directions already constructed, gives Cauchy order four for the classical CJS system.
~~~

**Proved — why the reduction used in S6 is legitimate.** The classical equations at zero odd fields give the bosonic metric and electric-field equations; the gravitino equation vanishes there. Even total derivatives preserve the ideal generated by the odd field jets. An invertible parity-preserving chart of independent and dependent superjets reduces to an invertible chart of its even coordinates modulo that ideal, and stability of independent jets in a chosen derivative direction descends to that chart. At linear field order the bosonic symbol test uses an arbitrary electric fluctuation with the metric fluctuation zero. A field-independent constant cannot change that test. Thus S6 uses BBH only on the bosonic quotient, with their coordinate-independent Koszul–Tate bound and the explicitly reduced descent. [BBH §6.2 and (6.16)](https://arxiv.org/pdf/hep-th/0002245v3#page=41) [BBH §6.4.1](https://arxiv.org/pdf/hep-th/0002245v3#page=43)

**Checked — S7.**

~~~markdown
The flux change \(j\Delta G_4\) has positive field arity, so it has no field-independent constant four-form part.
~~~

**Checked — S12, final reference.**

~~~markdown
[Barnich, Brandt and Henneaux, §6.1, §6.2 after (6.16), and §6.4.1, Theorem 6.4 and its closing remark](https://arxiv.org/pdf/hep-th/0002245v3#page=41).
~~~

**Checked — Edit 2, insert after the paragraph ending with S12.**

~~~markdown
*Correction, 3 December 2026.* The first released version attributed the degree-four conclusion for translation-independent CJS jets with fermions directly to BBH Theorem 6.4. The translation-independent bosonic comparison uses the reduced descent of §6.2 together with the Koszul–Tate conclusion of §6.4.1. The graded total-momentum calculation above supplies the degree-four CJS proof. This correction to the attribution leaves the component primitive and the audit verdict unchanged. An independent audit of a related note raised the point.
~~~

**Checked — Edit 3, entire line 281.**

~~~markdown
| BBH's Cauchy-order theorem and reduced descent for translation-independent forms | The four-plane resolution verifies the CJS jet split. The labelled total-momentum Koszul calculation proves the degree-four vanishing at positive field arity with fermionic jets. It gives the component potential primitive in T1 and hence the body identity for Souères–Tsimpis (4.15). For the bosonic comparison and its coordinate qualifications see [BBH, §§6.1, 6.2 and 6.4.1](https://arxiv.org/pdf/hep-th/0002245v3#page=41). |
~~~

**Checked — disposition.** The release can preserve both the sharp Cauchy order and the ordinary primitive with the stated justifications. The two closing-remark readings are compatible. The stronger conclusion about constants requires the §6.2 isomorphism. This submission is a sealed review for the director's approval of exact release text.
