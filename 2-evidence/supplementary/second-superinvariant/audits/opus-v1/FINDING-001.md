# FINDING-001 · The BBH theorem is cited for more than it states

**Severity: major** (attribution of the key locality input; the proof itself is rescued by the note's own direct check, so not blocking).

**Location.** Note p. 2, §2, paragraph "Proved. There is an ordinary local three-form a …", sentences 2–5; bibliography item [2] ("… Theorem 6.4 and the coordinate-independent qualification").

**What is wrong.** The paragraph says that Barnich–Brandt–Henneaux (BBH) give H^p_char(d_H)=0 for 0<p<n−q, then applies the result directly to CJS supergravity in translation-independent forms: "Translation-independent forms add field-independent constant forms, which cannot contribute to A. The theorem gives a primitive in the same local jet algebra." BBH does not state this.

1. BBH §6 assumes that all fields are bosonic ("we shall assume for simplicity that the fields are all bosonic", §6.1). CJS includes the gravitino, and the note keeps all gravitino terms.
2. The remark at the end of §6.4.1 says that the characteristic-cohomology results "hold only in the space of x-dependent forms". In x-independent forms the constant forms are *additional* cohomology. The remark does not say that they are the *only* additional classes. The note's sentence turns "additional" into "only".
3. "Coordinate-independent qualification" in [2] misnames that remark, which is about x-independence (translation invariance).

**Evidence.** hep-th/0002245v3, read via fetch [checked]. Theorem 6.4 in §6.4.1 "Cauchy order": a theory of Cauchy order q has H_0^p(d|δ)=δ_0^p ℝ for p<n−q. The remark closes §6.4.1, after the theorem and before §6.4.2. The bosonic assumption is in §6.1. The statement, range and section number cited in the note are otherwise correct [checked].

**Why the result survives.** The note's own "Proved, direct degree-four check" paragraph is translation-invariant: it is the Koszul complex in total momentum P at each positive arity, and it is Z2-graded through exact graded symmetrization. With the arity lifting in §3 (free stationary algebra = associated graded of the nonlinear one, release audit T1), it proves what is needed for bosons and fermions in x-independent forms. I re-derived it at sketch level [proved, sketch]: F_•(N_1)⊗_k N_2⊗…⊗N_r is free over k[P] via p_1 = P − Σ_{i>1} p_i, so Tor_7^{k[P]}(k, ·)=0 when pd ≤ 4, and S_r-invariants are exact in characteristic zero.

**Proposed fix.** Make the direct check the proof and BBH the model. Suggested replacement for sentences 2–5:

> *Proved.* At each positive field arity the direct degree-four check below shows that translation-invariant horizontal cohomology of the free stationary jets vanishes in form degree four, fermions included. The construction of §3 lifts the primitive arity by arity to the nonlinear stationary algebra. This is the translation-invariant, Z2-graded counterpart of Barnich–Brandt–Henneaux, Thm. 6.4, which gives H^p_char = 0 for 0<p<n−q at Cauchy order q. Their §6 assumes bosonic fields and states the result for x-dependent forms. Their remark at the end of §6.4.1 notes that constant forms are additional classes for x-independent forms. The CJS jet split, q ≤ 4, is the input below.

In [2], replace "the coordinate-independent qualification" with "the remark on x-independent forms closing §6.4.1; bosonic assumption of §6.1".

**Observation (outside this note; no edit made).** The same "constants only" phrasing appears in the released audit `I8/2-evidence/audits/AUDIT-torsion-class.md`, T1 (line 171), and in `work/invariant-check/outbox/VERDICT-invariant.md`. The controller may wish to pass this to the release owner.
