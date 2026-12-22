# Cross-audit of the T1 correction review

**Checked — verdict.** All seven edits in the controller’s 3 December proposal are accurate in the specified ordinary, formal CJS jet setting. I recommend Option A. The bosonic Page argument establishes the lower bound \(q\ge4\), and the released jet construction gives the matching upper bound. Option B would leave no false mathematical conclusion in T1 under its stated hypotheses. It would leave an easily misread attribution at line 167, the sharpness argument compressed at line 171, and the exclusion of a constant flux phrased in terms of weight. The degree-four primitive and the component verdict on (4.15) stand. My earlier account of the BBH closing remark was accurate about that passage in isolation and incomplete about BBH’s result as a whole.

**Checked — sources and anchors.** I read the v3 BBH paper at the passages below, the target audit at lines 164–171 and 281, and the controller’s seven-edit proposal. The target SHA-256 is 722b8a5e6e8f86bedc5ebd22514b0c13fd3bb28e3fa00d0b9ecf29b9eccf69ab. Each of the six old strings occurs once in its designated line. Edit 6 is an insertion. The escape-routes review agrees with its own commitment, SHA-256 6fa1553f846808d054b968c145ee2dcb168e7aeb08afb9527bf07cedaa2e4411.

## 1. Fermionic signs and hypotheses

**Checked.** BBH §6.1, printed p. 36, chooses bosonic fields to simplify the formulas and immediately describes the fermionic change as “extra sign factors”. The opening of Chapter 6 states the resolution hypothesis for the general descent. The more restrictive results for irreducible gauge theories discussed later are unnecessary here. For the three-form one uses a proper Koszul–Tate resolution retaining both stages of reducibility. Merely counting those stages supplies no Cauchy-order estimate. [BBH, Chapter 6 and §6.1](https://arxiv.org/pdf/hep-th/0002245v3#page=37)

## 2. The descent with no explicit coordinates

**Checked.** Theorem 6.2, (6.16), printed p. 39, descends from top form degree and antifield number \(k\) to degree \(p=n-k\), for \(0<k<n\). The remark following its proof on printed p. 40 explicitly replaces the final isomorphism when \(x\) is excluded. With \(D^p\) the field-independent constant \(p\)-forms in the chosen spacetime coordinates, the result is
\[
 H^{n}_{k}(\delta\mid d)\ \cong\ \cdots\ \cong\
 H^{p+1}_{1}(\delta\mid d)\ \cong\ H^p_{\mathrm{char}}/D^p .
\]
The constants occur at the antifield-zero end. A constant form has zero descent there. At positive antifield number it does not obstruct the intermediate isomorphisms. The endpoint \(p=0\) has its own formula (6.17) and is not used here. [BBH, Theorem 6.2 and (6.16)](https://arxiv.org/pdf/hep-th/0002245v3#page=40) · [Remark modifying the last isomorphism](https://arxiv.org/pdf/hep-th/0002245v3#page=41)

## 3. The two statements of Theorem 6.4

**Checked.** The displayed characteristic formula gives vanishing in \(0<p<n-q\) when forms may depend explicitly on \(x\). The top-degree Koszul–Tate statement gives \(H_k^n(\delta\mid d)=0\) for \(k>q\). The closing remark, printed p. 43, says that the latter holds “with or without an explicit coordinate dependence”. It also states that constant forms remain nontrivial on shell when explicit coordinates are excluded. [BBH, Theorem 6.4](https://arxiv.org/pdf/hep-th/0002245v3#page=43) · [Closing remark of §6.4.1](https://arxiv.org/pdf/hep-th/0002245v3#page=44)

**Proved.** For \(0<p<n-q\), substitution of \(k=n-p>q\) in the reduced isomorphism makes its left side zero. Thus constants exhaust the characteristic cohomology in that range in the translation-independent BBH complex. Their survival comes from the closing remark and their exhaustiveness from the reduced descent plus the bound. The deduction neither prescribes a natural superspace primitive nor settles the borderline \(p=n-q\).

## 4. The degree-seven Page class on bosonic fields

**Proved, using the release’s stationary equations.** In release signs the body Page form is \(P_7=jG_7-C\,dC/2\). Its derivative vanishes on bosonic stationary jets. Around zero flux its field-linear part at zero metric fluctuation is \(\star dC\). Suppose \(P_7=D_7+d_HJ_6\bmod I_{\rm bos}\), for a constant \(D_7\) and a regular translation-independent local \(J_6\). Take field arity one and then momentum degree one in an arbitrary three-form fluctuation \(c\). The constant disappears. The free three-form and graviton Euler operators begin at degree two, and prolongation only increases momentum degree. The only possible term from the primitive at this order is \(p\wedge L_0(c)\), with \(L_0\) its derivative-free linear part. Consequently one would have \(\star(p\wedge c)=p\wedge L_0(c)\) as an unrestricted polynomial identity.

**Proved.** Choose an orthonormal coframe, \(p=e^1\) spacelike and \(c=e^2e^3e^4\). Then \(\star(p\wedge c)\) is, up to sign, \(e^0e^5\cdots e^{10}\). Wedging with \(p\) gives a nonzero eight-form, whereas \(p\wedge p\wedge L_0(c)=0\). This evaluates a degree-one identity required *before* any on-shell specialization. It does not treat a non-null plane wave as a free solution. It excludes a regular primitive also for a formal series, since such a primitive would have this linear coefficient. Thus \([P_7]\ne0\) in the reduced, translation-independent characteristic group.

## 5. From the Page class to the full lower bound (S6)

**Proved.** At \(n=11,p=7,k=4\) the successive bidegrees (form degree, antifield number) are \((11,4),(10,3),(9,2),(8,1),(7,0)\). The last term is reduced by constant seven-forms. The nonzero reduced Page class therefore gives a nonzero \(H^{11}_4(\delta\mid d)\) for the *bosonic* theory. Here \(\delta\) is its own proper resolution: the metric and reducible three-form free blocks are the even-field blocks of T1, with the bosonic equations and their identities lifted in the same arity completion. Theorem 6.4 forbids this group if \(q_{\rm bos}<4\). The symbol test alone makes no assertion about primitives with explicit \(x\).

**Proved.** In the physical field jet algebra, the differential ideal of all gravitino jets is stable under the even spacetime total derivatives. The even field equations restrict to their bosonic equations, and the gravitino equation restricts to zero, including after prolongation. A parity-preserving invertible adapted jet coordinate change and its inverse reduce modulo the odd jets to inverse changes of even coordinates. Thus a full normal split with \(11-q\) stable derivatives would give a bosonic normal split with those same derivatives. This uses physical jet coordinates only. No projection of the full BV ghost and antifield complex is required. It yields \(q_{\rm bos}\le q_{\rm full}\). The seven stable directions in T1, lines 166–167, give \(q_{\rm full}\le4\). Hence \(4\le q_{\rm bos}\le q_{\rm full}\le4\). The lower-bound test concerns ordinary regular jets near the stated vacuum. [BBH definition of Cauchy order and Theorem 6.4](https://arxiv.org/pdf/hep-th/0002245v3#page=43)

## 6. Edit 1 — the normal split at line 167

**Checked — pass.** The preceding construction first obtains seven regular derivative directions on the free modules, then lifts the independent coordinates to the nonlinear equation quotient. The following paragraph really does use a labelled free resolution and subtract a full horizontal derivative at each arity. At fixed homogeneous weight in the release, derivatives have positive weight and undifferentiated fields can have weight zero. Thus the jet order is bounded even if the arity is unbounded. The edit correctly assigns the direct proof to T1.

## 7. Edit 2 — the opening of line 171

**Checked — pass.** Its five statements distinguish the numerical inequality \(4<7\), the coordinate convention in the displayed BBH result, the reduced deduction, the sign convention, and the independent graded CJS proof. T1 resolves one labelled factor by a resolution of length at most four over total momentum. At four-form degree the relevant homology degree is seven. Exact graded symmetrization and arity lifting include the gravitino.

## 8. Edit 3 — the sharpness statement

**Checked — pass.** Sections 4–5 above establish each implication, including nontriviality modulo constants, the degree shift \(11-7=4\), the contrapositive of the Koszul–Tate bound, and descent of a parity-preserving split. The full chain is Theorem 6.2, (6.16), *with* the remark modifying its last arrow. Saying “the remark after BBH (6.16) identifies” is understandable in context. For a fully explicit citation the controller could use “the descent in Theorem 6.2, with the modification after (6.16), identifies”. This is a pinpoint refinement only.

## 9. Edit 4 — excluding a constant flux

**Checked — pass.** The relevant body flux change vanishes at the flat vacuum and has positive field arity. Evaluation there kills every positive-arity term and detects a field-independent four-form. This explanation avoids assigning any general engineering weight to arbitrary background forms. In the release’s fixed scaling the old weight argument also applies here: elementary \(C\) has weight zero, one derivative has weight one, and the coefficient in question has positive relative weight. See the release’s order-two appendix *classical.tex*, engineering weights, and the torsion-class supplement, T1.

## 10. Edit 5 — the source citation

**Checked — pass.** The fixed v3 link opens the page with the qualification of (6.16). The other parts are explicitly identified by section and theorem. Their printed page numbers are 36, 39–40 and 42–43.

## 11. Edit 6 — correction and provenance

**Checked — pass.** The old sentence at line 171 attributes the conclusion directly to Theorem 6.4. The new paragraph correctly explains the two BBH ingredients and identifies the direct graded proof already present at line 169. The primitive and the T1 verdict survive. Opus FINDING-001 raised the attribution issue in an independent note audit. Crediting it with raising the question accurately describes the record.

## 12. Edit 7 — the inputs table

**Checked — pass.** The four-plane argument supplies the jet split. The labelled total-momentum calculation supplies the free vanishing, followed in T1 by the nonlinear lift. The body product rule then yields the (4.15) identity. The table is accurate as a dependency summary: the primitive is an input to that product rule, whose other input is the stationary Page equation.

## 13. What Option B would leave

**Checked.** Edits 2, 5, 6 and 7 already repair the principal attribution. Of the three retained lines, line 167’s older alternative appeal to BBH is defensible with the regular graded free theory, its normal split and the reduced descent just explained, but reads like a stand-alone citation if encountered before the correction. The old sharpness sentence is true by Sections 4–5, with the bosonic reduction and the reduced group left implicit. The old weight sentence is true for this particular homogeneous flux correction in the release’s coefficient convention. None requires a different value of \(q\) or a different component class. Option A makes these three hypotheses and deductions visible where they are used.

**Checked — disposition.** The companion wording proposal identifies exactly two sentences of v3 §2 for the director’s decision. The present audit concerns the seven proposed edits to T1.
