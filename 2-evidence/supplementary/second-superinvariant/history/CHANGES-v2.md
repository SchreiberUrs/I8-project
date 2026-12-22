# Changes to the proposed v2 of the note on (4.15)

## Needs Urs's approval

**Open.** FOLLOWUP-006 authorizes this version as a proposal. The two rows below are the complete wording differences from the combined approved abstract in FOLLOWUP-003 and FOLLOWUP-005. The opening sentence of the scope paragraph is shown on both sides for context.

| Location | Previously approved | Proposed v2 |
| --- | --- | --- |
| End of paragraph 1 | It vanishes where the identity is imposed, as in superspace, which is why at the level of closed superforms (4.15) appears as half of the anomaly invariant. | On a solution of the first-order Bianchi identities the two displayed forms are proportional modulo an exact form. Separately, a natural closed completion of the lowest components of (4.15) represents half the known anomaly class on classical superspace. |
| Scope paragraph | The result is proved in the ordinary component setting. Exactness in the full superspace complex, and the status of Eqs. (4.8) and (4.31)–(4.32) of Souères–Tsimpis, are outside its scope. | The result is proved in the ordinary component setting. The superspace comparison concerns natural closed completions of the lowest components on classical superspace. Global or topological statements, Eqs. (4.16)–(4.17), and the status of Eqs. (4.8) and (4.31)–(4.32) of Souères–Tsimpis are outside its scope. |

**Checked.** The first change separates an equality on supplied solutions from the theorem on natural closed completions. The second states the scope of that comparison and preserves the exclusions concerning the status of (4.8) and (4.31)–(4.32). The tracked change also makes explicit the exclusions for (4.16)–(4.17) and topology permitted in FOLLOWUP-003. The first two sentences added by FOLLOWUP-005 are preserved verbatim. Paragraph 2 retains the approved text. Mathematical typesetting and line breaking do not change the wording.

## Opus audit (FINDING-001 through FINDING-009)

| Finding | Disposition and change |
| --- | --- |
| 001 · Scope of BBH | **Checked · Applied.** Section 2 uses the positive-arity, translation-independent total-momentum Koszul calculation with graded symmetrization. Section 3 lifts the primitive. BBH supplies the bosonic model. Section 2 and reference [2] give its field and coordinate hypotheses and the precise remark on constant forms. |
| 002 · Abstract, hypotheses and scope | **Checked · Applied with changes.** The approved wording distinguishes a divergence of the body from the zero class of each proper lift, and explicitly conditions the amplitude test. Global and topological questions and (4.16)–(4.17) appear in the scope. Other suggested abstract details are handled in the body as directed, below. The superspace comparison follows the later wording decision. |
| 003 · Proof labels | **Checked · Applied.** Section 2 marks the stationary-algebra identification and kinetic/jet inputs as Reported. Section 4 separates the reported provenance, proved tree vanishing and conditional use of classification. Section 5 closes with the proved conclusion of Section 3. |
| 004 · Use of release inputs | **Checked · Applied.** Section 1 gives O2-superspace (audited), O1-first-order (proved, independent audit pending), and the opposite magnetic sign. The component theorem is uniform in the local composite correction. |
| 005 · Source pointers | **Checked · Applied.** Section 1 points to the text after (3.4) for the potential, (4.3)–(4.5) for the Bianchi signs, and (3.1)–(3.3) for the curved-index body including gravitinos. The authors' quantum qualification is attributed to the paragraph following (4.15). Section 4 cites (2.6) and the text after (3.7) for Hodge duality. |
| 006 · Expansion parameter | **Checked · Applied.** Section 1 uses ℓ⁶ throughout. |
| 007 · Authors' independence claim and global scope | **Checked · Applied.** Section 1 explains the count via distinct Weil-trivial twelve-forms and the equivalence test used here. It cites footnote 6 on the five-derivative case, checked in the v2 primary source (printed p. 12). Section 2 states the local topological scope. |
| 008 · Off-shell Page representative | **Checked · Applied.** Section 4 specifies the regular representative for the pure-metric restriction and explains why Euler multiples from other lifts leave the amplitude unchanged. |
| 009 · Presentation | **Checked · Applied.** Forced page breaks removed. Date line reads “Draft v2 · 3 December 2026.” The reported fixed-coordinate illustration at the end of Section 3 was checked against the release supplement, §5, subsection on (4.15). This example concerns only (4.15). The title block and PDF metadata retain “AI agents under human direction.” |

## Proposed for Urs

**Reported.** Opus FINDING-002 also proposed naming O3-classification in the abstract, specifying the formal, translation-independent local category on a contractible patch in characteristic zero, explicitly quantifying over every first-order solution with a local composite correction, and applying proof-status labels in the abstract. The proposed v2 retains the approved abstract style. The release claim and conditional status appear in Section 4, the local category in Sections 2–3 and the uniform quantifier in Section 1. The proof-status labels remain in the body.

## Escape-routes audit of the v1 note

| Finding | Disposition and change |
| --- | --- |
| F-001 · Sources and fairness | **Checked · Applied.** Section 1 gives the additional pointer after (3.4) and preserves the distinction between the authors' conditional classical construction and their quantum qualification. |
| F-002 · Locality and exactness | **Checked · Applied with changes.** Sections 2–3 retain the Tor calculation, arity lifting, Page product rule, compatible off-shell representatives and proper BV argument. The BBH attribution follows Opus 001. The two audits agree on the direct calculation. |
| F-003 · Abstract and four-graviton test | **Checked · Applied.** The abstract distinguishes the stationary density from every proper lift. Section 4 includes exchange trees, specifies the off-shell representative, and marks injectivity as conditional on O3-classification. |

## Cross-audit and verification

**Checked.** New Section 5 gives the signed (4.8)–(4.15) identity and names its check script. It distinguishes proportionality for supplied Bianchi solutions, the nonzero class of natural closed completions of the low classical components, the primitive on a chosen split chart, and the ordinary component quotient used in (4.29). It identifies the explicit Chern–Simons monomial in the residual. This uses the sealed escape-routes memo and the sealed invariant-check cross-audit. The separate standalone classification of (4.8) and the analysis of (4.31)–(4.32) remain outside the note.

**Checked.** Both existing form-check scripts were rerun on one idle-priority core. All eight original and all seven related checks passed, including the sign and wedge order in the new identity. Neither script required edits. The final source compiles offline, and the five rendered A4 pages were inspected.
