# Audit of note-4-15 ("On the second eight-derivative superinvariant of Souères–Tsimpis")

**Verdict: ready after listed corrections.** No blocking error was found. The mathematics is sound in substance. The central claim holds in the stated category: for any first-order Bianchi solution of the kind the authors assume, the body density of (4.15) is a horizontal divergence modulo the classical Euler ideal, with the local ten-form primitive a∧H, and every proper ordinary local BV lift has zero class in H^{0,11}(s_0|d_H). The corrections are one **major** item (the Barnich–Brandt–Henneaux citation is attributed more than it states; the note's own direct check carries the proof), six **minor** items (abstract precision, labels, unused release citations, equation pointers, notation, fairness and global scope) and two **nits**.

*Audited object* [checked]: the seal `work/invariant-check/outbox/COMMIT-note-4-15.txt` matches `note/note-4-15.tex` (c7a88693…), `note/note-4-15.pdf` (6e2c3114…) and `checks/check_forms.py` (43fff765…). The PDF has 4 A4 pages and was rendered and read.

## Findings

| # | Severity | Location | Issue |
|---|---|---|---|
| 001 | major | p. 2 §2 "Proved", ref [2] | BBH Thm 6.4 is stated for bosonic fields (§6.1) and x-dependent forms. Its remark does not say constants are the *only* extra x-independent classes. The note's direct Koszul check should carry the proof. |
| 002 | minor | abstract | Separate the density statement from the BV-lift statement; label the four-graviton sentence *Conditional* and name O3-classification; state the formal category and uniformity in G^(1); add the missing non-claims. |
| 003 | minor | §2, §4 | Labels: release imports marked *Checked*; "Checked input" not in the vocabulary; "two proofs" for a conditional argument; the proved conclusion sits in the conditional paragraph. |
| 004 | minor | ref [3] | O1-first-order (proved, not audited), O2-superspace and the quartet are cited but unused; the release sign convention is opposite to ST's. |
| 005 | minor | §1, §4 | ST pointers: dC=F is after (3.4), not (4.3)–(4.5); the constitutive law is (2.6) and the text after (3.7), not (3.3)–(3.7); "immediately after (4.15)"; address the "(11,0)" clause. |
| 006 | minor | §1 | "t = ℓ^6" is not ST's notation; ST's t is a torsion operator, (2.10)–(2.11). |
| 007 | minor | §1, §4, abstract | Fairness: ST's "independent" names no equivalence relation; their footnote 6 already separates local from global removability. State that global sectors are out of scope. |
| 008 | nit | §4 | The pure-metric vanishing holds in the M_b = ⋆F_b representative; say that other lifts differ by Euler multiples. |
| 009 | nit | layout | Forced page breaks; draft date line; optional cross-check from TORSION-CLASS §5; author line correct. |

## What was checked, by brief item

**1. Mathematics.**
- *Identification of (4.15)* [checked]. ST's (4.3)–(4.5), (4.12)–(4.15) give Z − K = ½gFC + Mg = g∧(M + ½F∧C), with dZ = ½gF² and dK = ½gF² mod the classical seven-form equation. I re-checked this with my own graded-algebra script (`../checks/recheck_identity.py`, not derived from check_forms.py), which also checks the off-shell identity A∧H = d(a∧H) + a∧E + R∧H and the + sign of aE. All pass.
- *Characteristic cohomology and jet bound* [checked source; proved, sketch]. BBH hep-th/0002245v3 §6.4.1 Thm 6.4: Cauchy order q ⇒ H_0^p(d|δ) = δ^p_0 ℝ for p<n−q. Their Cauchy order is the least q such that some independent jet coordinates are stable under ∂_μ for μ = q,…,n−1. The note's jet split (7 regular momenta, depth ≥ 7 from resolution lengths 2, 2, 4) gives q ≤ 4 in that sense. The kinetic resolutions are exact by the rank/grade criterion; the free syzygies are in order-two classical.tex. The scope problems with the citation are FINDING-001.
- *Local primitive* [proved, sketch]. The labelled total-momentum argument is correct: F_•(N_1)⊗_k(rest) is free over k[P], so Tor_7 vanishes at pd ≤ 4, and graded symmetrization is exact in characteristic zero. The arity iteration with full d_H at each step yields a formal local primitive of fixed weight: finite jet order, formal series in undifferentiated fields. This is local in the usual perturbative-gravity sense and is not a solution-by-solution de Rham primitive. The note says so explicitly.
- *Off shell modulo the Euler ideal* [checked]. R := A − d_H a and E := d_H H lie in the prolonged classical ideal for compatible lifts, by construction and by O2-classical-isomorphism. The displayed identity is exact off shell. The BV step (Euler-multiple body removed by a canonical change; lowest antifield term removed by ghost-Euler differentiation, strict KT acyclicity and the graded ghost count, both reducibility stages kept) is correct. It matches order-three classification.tex, final subsection.
- *Scope* [checked]. The claim is in the ordinary component category, and superspace exactness is excluded. Global sectors are not excluded explicitly (FINDING-007).
- *Four-graviton test* [checked]. The contact and exchange trees vanish: at zero flux the classical flux equation has no source, and fermion parity forbids a fermion source. Injectivity is correctly conditional on O3-classification; order-three length.tex gives one line at r=6 and excludes independent starts at five or more points.

**2. Quotations and references** [checked via fetch of arXiv v2; the shells cannot reach arXiv]. Both quotations are verbatim. §4.1 is on printed pp. 14–15 per the ToC. (4.4), (4.12)–(4.15) and (4.29) are as cited; (3.1)–(3.3) contain the gravitino terms. Bibliographic data match the APS/INSPIRE record. The journal full text was not accessible. Pointer corrections are in FINDING-005 and FINDING-006. Release: all 12 cited release files are byte-identical to the hashes the note was prepared against. O2-classical-isomorphism and O3-classification say what the note says; O1-first-order and O2-superspace are unused (FINDING-004). AUDIT-torsion-class T1 and TORSION-CLASS §5 exist and contain the cited material; the note's §§2–3 follow them closely.

**3. Fairness** [checked]. The authors' quantum-consistency caveat and conditional classical count are represented accurately and without overstatement. Two context sentences are missing (FINDING-007).

**4. Presentation** [checked]. Every body paragraph has a label, though some labels are wrong (FINDING-003). The abstract needs restructuring (FINDING-002). The note states what is not claimed, partly (FINDING-002, 007). The author line is "AI agents under human direction", in the PDF metadata too, with no human named.

## Comparison with the first audit (escape-routes AUDIT-note-4-15.md, read after the view above was recorded in NOTES.md)

Its seal was verified (sha of AUDIT and three FINDINGs match COMMIT-audit-note-4-15.txt). **Agree:** the proof stands; the abstract should separate the density from the BV-lift statement (its FINDING-003 = my FINDING-002 item 1); dC=F should be pinpointed after (3.4) (its FINDING-001 = my FINDING-005 item 1); quotations, fairness of the quantum caveat and bibliographic data pass. **Not raised there:** the BBH bosonic and x-independence scope (FINDING-001); labels (003); unused or unaudited release claims (004); the constitutive-law pointer and the "(11,0)" clause (005); the t notation (006); footnote 6 and global scope (007). **Differ:** it calls the four-graviton route "a second proof". The note labels it *Conditional*, and I keep that distinction (FINDING-003 item 4).

## Limits of this audit
- arXiv v2 and BBH were read through a fetch tool that paraphrases and returns only short quotes. Quotations were confirmed as exact strings. The printed page of the quoted sentence (p. 14 or 15) was not pinned; the note's "pp. 14–15" is safe either way. Footnote 6 was seen only through the tool's paraphrase plus a short quote.
- The release certificates (cauchy-four-plane.json, strict KT acyclicity, O2-classical-isomorphism) were not rebuilt. Their statements and uses were checked.
- Resource use: reading plus one small exact-arithmetic script; well under 1 CPU-minute. No blind area was opened. Nothing was written outside `work/audit-note-4-15/`.

*AI agents under human direction · audit-note-4-15 (Claude Opus) · 2 December 2026*
