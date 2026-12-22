> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-paper3-g4a/AUDIT-paper3-g4a.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-paper3-g4a/AUDIT-paper3-g4a.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# AUDIT — paper 3, group G4a (absolute nine-plane class; seven-field upper bound)

Fresh, independent auditor (Claude, Cowork), 20 Nov 2026, 06:37–07:30Z (device clock). Brief: `BRIEF-audit-paper3-g4a.md`. I did not produce any of the work under review. I wrote only in `work/audit-paper3-g4a/`. Nothing in `loop/`, `work/paper3/`, `work/note9-check/`, other audit folders, `archive/` or the public `I8/` was modified. I used no helper agents. No human expert has reviewed this. "Verified" below means recomputed or rederived here, with my own code unless I say "replay" (B's code rerun read-only). Modular ranks are lower bounds over Q for reductions of integral data.

---

## 0. Released claim: read first

**R1. The released seven-field upper bound is not proved.** Public `I8/2-evidence/CLAIMS.yaml`, item `open-chi9` (and `two-loop/chi9-seven/CHI9-SEVEN.md` §5, `two-loop/chi9/CHI9.md` lines 3, 302, 327, 404, `two-loop/README.md` line 10) states that the seven-field system has at most 2,234 coordinates and at most 1,472 conditions, i.e. dim H¹_rigid(7) ≤ 1472. I confirm that its derivation is broken, at two independent places:

1. **Grading.** The 258 "symmetric" high-angular contact columns of the archived single-Gram argument (I8r13 output 20261108-163540Z, "dress by two masses"; rebuilt in `REBUILD-SYMMETRIC-CONTACTS.py`) have physical spinor degree 28, i.e. momentum weight 22, not the required 20 (degree 24). I checked this with my own driver: on the published integral frame 18002, dilating all physical spinors by 3 multiplies **all 258** columns by exactly 3²⁸ (not 3²⁴), and the undilated values reproduce the published row. Track B's independent check (frame 18001, factor 2, ratio 2²⁸ on all 258) also replays against the published row. The 258-square determinant therefore certifies weight-22 functions; the claimed surjection of the 403-column family onto the weight-20 high-angular target is unproved.
2. **Restoration.** Even with correct grading, lower-label contacts cannot remove the high-angular parts of genuine hook contacts. Track B's exact three-coordinate functional ℓ = (−4, 3, −7) annihilates both possible lower-family values at the test point, exactly (I recomputed both pairings: 0 and 0), but not the hook (I recomputed ℓ(Φ_hook) exactly from the stored rational components; residues 763, 759, 56159 at 1009, 1013, 65537). It is also nonzero on every one of the 204 released hook columns (zero sets {177} at 1009 and {100} at 1013 are disjoint). The archive's step "restoring all higher-angular values preserves exactly this reduced read" (outputs 180407Z and 185110Z) is the premise that fails.

The value 1472 is **not known to be false**. No released theorem depends on it, and no other released claim changes (the conditional claim `T2-cancellation-condition` only lists CHI9-SEVEN as evidence). The single-Gram existence statement (a regular primitive after one multiplication by the six-momentum Gram determinant) and the 2,234-coordinate presentation are unproved.

**R2. The replacement bound ≤ 542 is not yet audit-grade.** Its structure is correct and all its finite certificates replay (§3.2). But its key new step, premise (P3) below, is argued in prose by one agent and I could not verify it. Without (P3) the remaining audited ingredients give only dim H¹_rigid(7) ≤ 1988, which does not recover 1472.

**Recommendation for Urs** (§5.3): publish a correction to `open-chi9` (and editorial notes in CHI9-SEVEN.md, CHI9.md and the two-loop README) saying that the 1,472/2,234 estimate has a proof gap. My preferred option (A) does not put a new number into the public claims file until (P3) has been audited. Option (B) adds 542 with its premises and status. Track B's proposed wording needs four corrections (§3.4).

---

## 1. Verdicts

| Item | Verdict | Summary |
|---|---|---|
| **G4a.2** Seven-field upper bound (released claim) | **(c) gap** | (i) Original proof broken: **confirmed**, at the two places in R1 (grading checked independently with my own dilation test). (ii) The 542 argument: rank–nullity structure correct; ambient counts 403/2231, value ranks 38+736+672=1446, contact rank 653 at two primes, couplings and arithmetic all verified or replayed; **premise (P3) unverified**. It is the crux. (iii) 1472 and 756 follow from 542 only under B11's premises, which include the new (P3); they do not follow as released, and the 2,234-coordinate presentation is not recovered. (iv) B's public wording needs corrections. |
| **G4a.1** Absolute nine-plane class | **(b) verified with corrections** | The definition of the absolute complex (B9.1) is sound and matches Def. `def:absrel`(1). The 262-observation absolute failure is verified (I recomputed the strategy audit's determinant, 13632 mod 65537). Correction: the A-0019 262-square minors are **not** a recheck of this claim; they concern ambient covariant families on upper observations. The conditional absolute zero (B9.2) is an implication from imported string premises (S1)–(S4), Apéry's theorem and one unaudited internal return step. **Confirmed:** it is a conditional prediction of P6 type, not evidence. Its arithmetic (16-radius filter, exponent list, 2/189, T-duality weights) is verified. Text for the placeholder: W11. |
| **G4a.3** Paper wording | **(d) as currently worded** for the seven-field upper bound (Prop. `prop:sevenbounds`, its status paragraph, table row 19, §chi9); (b) elsewhere | The draft states 1472 as a single-agent result and asserts the single-Gram primitive ("the exponent one is sharp"). Both must change. 17 Old/New corrections (W1–W16 and W18; W17 is not used), all Old strings verified verbatim and unique in the snapshot and in the current files. They supersede G2 C4–C6 and the G3a wording on 2,234/1,472. |

---

## 2. What I did independently

All scripts are in `scripts/`, outputs in `results/`.

| Check | Result | Script → output |
|---|---|---|
| Five B11 contact blocks: full column rank mod p (own elimination) and stored selected minors | scalar 19 (357; 694), alternating 126 (965; 952), historical 119 (584; 44), hook 228 (49; 997), square 161 (865; 941) at 1009; 1013. Every family has full column rank = number of recipes. Sum 653 at both primes | `g4a_b11_checks.py` → `b11_checks.json` |
| Frames | the same 244 source frames at both primes; added isotropic rows agree on 243 (each prime's completion is separately exact; I checked exact isotropy on the first 20) | idem |
| Bound arithmetic | 1446; 1188; 535; **542**; 537; 1195; without (P3): 1988; without (P3) and C: 2641 | idem |
| Separator | lower seed rows pair to 0 and 0 with ℓ exactly; ℓ(Φ_hook) recomputed equals the stored fraction; residues 763/759/56159; components 719, 349, 927 mod 1009; auditor-convention input gives 208; released column 0 residues 711/68/51397 | idem |
| 220 couplings | det = −3/32; the functional (1/4, −13/32) kills the alternating column and gives 3/32 on the symmetric one | idem |
| Grading of the 258 | B's doubled values = 2²⁸ × published row (frame 18001); **own dilation by 3 on frame 18002: all 258 scale by 3²⁸** | `g4a_dilation.py` → `dilation_18002_x3_*.json` |
| Degrees of the five new families (recipe structure) | scalar 19, alternating 126 (78+18+3+27), square 161 (54+53+54), hook 228 (117+87+24): all degree 24. Scalar patterns have 6 masses; symmetric patterns 2 masses on X⊗X (20) → 28. Historical N,J family not counted | `g4a_degree_count.py` → `degree_count.json` |
| Ambient counts | T = 184+941+1106 = 2231; H = 184+200+19 = 403 (paired degrees once, middle degree even Fourier copies; archive tables); raw jets 4, 3, 0 | `g4a_ambient_counts.py` → `ambient_counts.json` |
| Value ranks of the rotation rows (no derivative rows) | **replay** of B's code (read-only copy, cloud): scalar 38; prior 110 → 72, 220 → 482, 310 → 112, 400 → 70 (736); later block 672 = 445+103+99+17+8. Total **1446** | `g4a_replay_prior_values.py`, `g4a_replay_scalar_later.py` → `replay_*.json` |
| 262 plane-boundary matrix (strategy audit's assembly) | determinant 13632 mod 65537 (own elimination) | `g4a_b9_checks.py` → `b9_checks.json` |
| 16-radius filter | own construction of the 16 weights; constant moment 1, all 15 other moments 0; weights and radii identical to B's stored ones | idem |
| T-duality four-radius weights | moments (r⁰, r⁻², r⁻⁴, r⁻⁶) = (1, 0, 0, 0) | idem |
| 2ζ(3)/189 | (8/8505)/(4/45) = 2/189 | idem |
| Radius exponents | union from the stated lower shapes and pencil exponents equals B's list of 15 | idem |
| Paper Old strings | 17 corrections, each Old occurs exactly once in the snapshot and in the current draft | `g4a_corrections.py` → `corrections.md` |

Not done: I did not re-derive the fibre-model computations behind the separator (hook components, lower seed rows); NOTE-9's independent implementation and B's ordered-determinant implementation agree up to a documented sign convention, and both give a nonzero value. I did not audit the commutative-algebra return of NOTE-B-0009-23, the radial pencils (NOTE-B-0009-29/30), the string premises, or B9.3.

---

## 3. Findings on G4a.2 (seven-field upper bound)

### 3.1 Where the original proof breaks

The released count is 1472 = 2234 − 762, with 2234 = 2231 (leading angular two, T) + 3 (parity-reduced jets) and 762 = 761 contact directions + 1 jet direction (CHI9.md line 327; CHI9-SEVEN §5). This presupposes that the leading angular-four/six target H (dim ≤ 403) has already been removed by contacts without using up angular-two conditions. That removal is the single-Gram step of output 163540Z: "the 258 symmetric, 126 alternating Cartan, and 19 elementary scalar directions jointly span the whole parity-reduced 403-dimensional leading target … the comparison is onto for every admissible input", followed by "Use the preceding surjectivity to remove angular four and six, allowing the original leading angular two to vary." Equivalently (NOTE-9 §5), the count needs dim C ≥ 403 + 761 by a block-triangular argument in which the 761 reads survive the high restoration (180407Z: "restoring all higher-angular values preserves exactly this reduced read"; 185110Z: "high restoration by small chiral contacts leaves those reduced rows unchanged").

- **Break 1 (grading)** is in the "Last contact image" paragraph of 163540Z. X(z) has two five-row determinants with four physical rows each (degree 8) and two open physical spinors (2), so degree 10. X(z)·X(w) has degree 20, and two pair masses (4 each) give 28. Weight 20 needs 24, as the scalar family has (six masses). The rebuild in `REBUILD-SYMMETRIC-CONTACTS.py` reproduces the archive's recipe faithfully (its convention control matches the archive matrix mod 1009), so the release inherits the error. Verified by two dilation tests (§2).
- **Break 2 (restoration)** is in the right-inverse claim. The pointwise certificate shows that at frame 89801 the hook's high-angular value is not in the span of any lower-family values, with arbitrary pointwise coefficients. So no lower-label correction removes it, and the "403 + 761" triangular structure is unavailable. This also explains the NOTE-9 overflow (1461 + 779 > 2231): rotation rows valid only on high-free objects were combined with contact ranks measured on objects with unremoved high parts.

Each break alone suffices to invalidate the derivation. Break 2 is independent of the grading, because the witness rules out all corrections confined to the lower chiral label families, of any weight.

### 3.2 The replacement argument (≤ 542)

**Structure.** Let H, T be the leading angular-four/six and angular-two forbidden spaces, Y ⊆ H ⊕ T the simultaneous leading values of admissible representatives, including homogeneous changes, and C ⊆ Y the genuine contact image. Then:
- dim H¹_rigid(7) ≤ dim(Y/C) + 7. The rigid class maps linearly to Y/C, and its kernel maps to the raw jet space (4 + 3). The kernel of that map is exact by (P4). This filtered injectivity argument is correct given (P1), (P4).
- dim Y ≤ dim im(Y → H) + dim ker(Y → H) ≤ 403 + dim ker R|_T. This is rank–nullity, correct **given (P3)**: ker(Y → H) ↪ ker R.
- dim ker R|_T ≤ 2231 − 1446, because the rows are 1446 independent functionals on T, certified by explicit weight-20 sections in T. The later-block rows annihilate all prior-label copies, so 774 + 672 is a block-triangular lower bound. All six pieces (38, 72, 482, 112, 70, 672) replayed here with B's code. The NOTE-9 checker had independently replayed 38 and 672.
- dim C ≥ 653: block-triangular on isolating reads. Label support gives the zero blocks: hook ⊗ hook ⊂ labels ≤ 422 (no 440); the symmetric (2)⊗(2), alternating (1,1)⊗(1,1) and scalar families have no 422/440; the alternating family has no 400 (two-column diagrams), and its 220 content lies on the copy vector (13/32, 1/4), which the second 220 read kills exactly. The diagonal minors are nonzero at 1009 and at 1013 on common integral frames (verified). Note that B11_bound.py checks only the diagonal minors; the off-diagonal zeros rest on these representation-theoretic facts and on the exact couplings, not on a stored full matrix.
- 1188 − 653 + 7 = 542 (verified).

**Premises.**

| | Premise | Source | Status |
|---|---|---|---|
| P1 | Regular fixed-six-plane primitive for every source in the class | archive 153359Z | imported, single agent (as for 1472) |
| P2 | dim H ≤ 403, dim T ≤ 2231 (section counts, Fourier parity in the middle degree) | archive tables | imported; totals recomputed here |
| **P3** | **On ker(Y → H) the rotation rows vanish** | **new (NOTE-B-0011-4, REPORT-B-0011)** | **prose only; not verified** |
| P4 | Successive-jet ceilings 4+3 and normality/Euler extension once all forbidden parts vanish | archive (undressed normal-descent criterion; 154454Z) | imported (as for 1472) |
| P5 | The five families are genuine weight-20 contacts | archived recipes; B11 | degree 24 verified for four families; closedness inherited |

**The crux, (P3).** B's argument: on ker(Y → H) the high sections vanish, also at regular four-spans by specialization. Positive ghost degree is locally exact on the hard-pair chart, so a local eleven-dimensional primitive P exists. After averaging over the stabilizer, P's five-plane value is angular scalar. "The difference is joint and invariant under the internal rotation", so its angular-three rotation gives R(T) = 0. The angular bookkeeping is sound: B changes the transverse angular degree by ±1, the leading five-plane value has only even angular parts, so B-invariance gives X(T) + Y(H) = 0 at angular three, and the angular-scalar part of P cannot reach angular three.

The weight rests on the sentence in quotes, which is asserted, not derived. Two justifications are possible, and neither is written out:
- **(a) Equivariance.** The fixed-six-plane primitive F, after averaging, is equivariant under the stabilizer of its six-plane, and P under the stabilizer of the four-span. The difference is then invariant under any rotation that lies in both stabilizers at a split four-span. This route needs: that B_{e01+e23} is the fibre-model generator of such a common stabilizer element (the original form of this step, NOTE-B-0005-5, says "fixed by internal Spin2 and by transverse Spin5"); that F is regular and equivariant at four-span configurations; and that this survives the specialization from five-plane leading values.
- **(b) Generation.** Local closed ghost-zero objects at a split four-span are generated by balanced augmented-determinant cofactor products. For those, B proved B Θ = Θ(Q_L − Q_R) with q_L = q_R. That proof covers the explicit contact recipes ("including more degenerate limits by polynomiality"), not arbitrary local objects.

Either route is plausible. Neither is in B's text, and I could not verify the fibre-model identification in (a) within this audit. This is where NOTE-9's alternative (A) lived ("some genuine contacts are not B-invariant"). B has excluded (A) for the 403 + hook contacts, but the step must hold for the leading values of admissible representatives, and those are not serialized, so (P3) cannot be tested numerically at present. The same step was used in the withdrawn bound 756 (NOTE-B-0005-5). What failed there was the restoration premise, not this step. I found no evidence against (P3); it is unproved, not refuted.

**How much rests on (P3).**

| Ingredients | Bound on dim H¹_rigid(7) |
|---|---|
| P1, P2, P4, P5 (no rotation rows) | 2634 − 653 + 7 = **1988** |
| + P3 with only the rows replayed independently by the NOTE-9 checker (38 + 672) | 2634 − 710 − 653 + 7 = **1278** |
| + P3 with all 1446 value rows (B11; all replayed here) | **542** |

So 1472 is recovered only through (P3) or through some other restoration-type argument.

### 3.3 Do 1472 and 756 follow?

- Numerically yes, under (P1)–(P5): 542 ≤ 756 ≤ 1472. But the premise set differs from the released one by the new (P3).
- The released statement is about a specific presentation ("J₇u + U₇h = a₇, at most 2,234 coordinates"), which assumed the single-Gram removal of H. That presentation is not recovered. The new bound concerns dim H¹_rigid(7) through the undressed leading map retaining H. Its natural coordinate count is dim Y + 7 ≤ 1195 under (P3), or 2641 without it.
- The proofs of 102, 33, 13 are withdrawn, and nothing recovers them. 756 has no independent value once 542 is stated.
- The lower bound 5 (and dim L₇ ≥ 5) is unaffected. Then dim(H¹_rigid(7)/L₇) ≤ 537 under (P1)–(P5), and ≤ 1983 without (P3).

### 3.4 Track B's proposed public wording

B's text: "The seven-field Ward problem and χ₉ remain open. The archived single-Gram construction uses a misgraded preliminary contact block, so the stated 2,234-coordinate presentation requires repair. An independent undressed calculation gives at most 542 remaining conditions under the fixed-plane and normal-extension comparisons. The particular source and compatible lower-choice maps still need to be constructed."

Corrections:
1. It names only the grading defect. The restoration failure is independent and survives any regrading. Both should be named, or a neutral phrase used ("has a gap").
2. "Independent" is misleading. The calculation is by the same track, single agent, and only partially audited.
3. The premise list omits the new hard-pair rotation step (P3), the premise everything depends on, and the section counts (P2).
4. "Remaining conditions" should be tied to dim H¹_rigid(7). The text should say explicitly that the released 1,472 is withdrawn as a proved bound and is not known to be false.

---

## 4. Findings on G4a.1 (absolute nine-plane class)

### 4.1 The complex (B9.1)

Sound, and it matches Definition `def:absrel`(1). Restricting to y-independent zero modes per unit internal area is a consistent truncation: the antibracket of integrated zero-mode functionals is the restriction of the eleven-dimensional one. So s₉ = (r₉S₀, −) squares to zero and o = r₉π₁₁(S₁, S₂) is s₉-closed. Points to make explicit in the text (done in W11):
- the free data and the lower branch r₉S₁, r₉S₂ are held fixed (absolute plane-only redefinitions of the lower branch are *not* allowed; this is the version that Corollary `cor:torusexclusion` needs);
- the allowed invariant tensors are those of the *connected* stabilizer Spin(9)×Spin(2), including ε_N (and ε_H), with averaging over the simultaneous orientation reversal, which preserves the source;
- regularity excludes inverse masses and Gram determinants, so absolute exactness is a statement about local plane cochains.

### 4.2 The 262 released observations fail as an absolute separator

Verified. B constructed 262 regular weight-20 plane counterterms with zero lower curvature and zero ordinary channel residues. Their 262×262 matrix on the released fixtures has determinant 13632 mod 65537 (two contraction routines; also 585 mod 1009). The strategy audit assembled the matrix independently, and I recomputed its determinant from the stored matrix with my own elimination: **13632 mod 65537**.

**Attribution correction.** The brief (and possibly the controller's notes) cite A-0019 as an independent recheck. The A-0019 262-square minors (62 and 660 mod 1009; 64855 and 22490 mod 65537) are for *ambient generally covariant* nine-field families (D⁹R²F⁷, D¹¹F⁹) on the 262 *upper* observations. They price the lower calibration of the relative detector, a different statement. They should not be cited for the absolute failure. The paper's current attribution (to the strategy audit) is correct. W8 adds B's second routine and this clarification.

Scope, correctly stated in the draft: this rules out every linear combination of these observations. It says nothing about other momenta, slopes, components or lower slots, so no absolute nonvanishing follows.

### 4.3 The conditional absolute zero (B9.2): premise classification

| Ingredient | Kind | Status |
|---|---|---|
| (S1) Tadpole-free perturbative type-II S-matrix on a flat circle at 16 finite radii; Ward identities; unit-normalized tree factorization (Sen, arXiv:1609.00459, 1607.08244, 1508.02481) | **imported physical premise** | standard in string theory; not established for this purpose; P6 type |
| (S2) Fixed-radius low-energy expansion with massless hard/soft decomposition; locality up to tree poles at weights 6, 12, 18 | imported physical premise, plus internal counting (soft-loop weight 7 per 9D loop; parity from ten-coordinate inversion with (−1)^{F_L}) | the counting is plausible and was replayed by B (`B9_string_projection.py`); the expansion itself is a premise |
| (S3) Geometric scalar soft identity for complete amplitudes with flat-background transport | **imported physical premise** | the strategy audit (P6) already lists the analogous transport as an "additional matching premise" |
| (S4) Lower physical matching: radius profiles 1+r⁻², 1+(5/3)r⁻²+r⁻⁴, 1+r⁻⁶ (arXiv:1510.01667, 1405.6226, 1308.6567); measured six-state normalizations; 7- and 8-state flag/transverse uniqueness; true-dilaton slope; gauge decoupling | literature computations (accepted, not rechecked here), project measurements (six-particle check, audited in G3a: one component only, genus three via Green–Wen arXiv:1904.13394), project uniqueness theorems | conditional on (S3) for the all-state extension |
| Radial pencil and exceptional exponents (NOTE-29/30) | internal algebra | B has an independent replay (144 minors, 40 kernels); not rechecked here |
| 16-radius filter; exponent list; constant moment | algebra | **verified here** |
| ζ(3)-irrationality descent | **theorem** (Apéry 1979), applied to u + (2ζ(3)/189)v | applicability needs u, v rational in a common frame, which comes from (S4)'s coefficient descent; the ratio 2/189 is verified |
| Return to ordinary BV (NOTE-23): depth ≥ 2, local cohomology bound, conservation Koszul, 12×12 Clifford minor 128, induction on arity | internal mathematics, single agent | **not audited**; plausible standard commutative algebra; the minor is stored (`B9-ordinary-return.json`) |
| Tadpole-free circle, fixed-radius factorization, scalar soft identity (the brief's list) | = (S1), (S1)/(S2), (S3) | |

**Conclusion.** The result has the logical form "perturbative string theory exists with properties (S1)–(S3) and reproduces the classical lower data (S4) ⇒ r₉[O] = 0 absolutely". It is therefore a **conditional prediction of P6 type, not evidence** about r₉[O]. It improves on Prediction `pred:circle`(3) in that it uses neither the compact quantum action principle nor a source/measure comparison between quantum CJS and string theory. Like P6, though, it imports the physical existence and properties of the string S-matrix and the identification of its lower couplings with the classical branch. A single exact absolute witness would refute one of (S1)–(S4) or the return step. Even if the prediction is true, it does not bear on cancellation by itself. An absolute zero is what the two-torus premises allow under cancellation, so the prediction would only remove the two-torus route to exclusion and leave the relative detector as the discriminating test. B's own report states the scope correctly ("A string-independent proof of membership of the full ordinary source remains open").

### 4.4 Minor points

- The draft's current bullet (sec:absolute, item 4) lists only "amplitudes at sixteen radii, Ward identities and factorization, and Apéry". It omits (S2), (S3), (S4) and the return step. W9 and W11 fix this.
- The six-state numbers that B uses for genus two and three (1219454416688625π⁴/64 and 9032995679175π⁶/224) are the B₂ and B₃ entries of SIX-PARTICLE-CHECK. B₃ is labelled there "nonzero circle modes of one-loop CJS". Using it as the string genus-three datum goes through the Green–Wen relation (G3a). This dependence should be visible; W11 cites it.
- B9.3 (degeneration rows, the eight-plane normalized projection) is outside G4a's brief and was not audited. W11 labels it so.

---

## 5. Proposed text

### 5.1 Relation to the corrections queue

W1–W3 and W4 supersede G2's C4, C5, C6 and the NOTE-9/ALERT interim wording in the queue. W18 supersedes the G3a wording on "2,234/1,472 under the archived extension hypotheses" in §chi9. G2's C9/C10 (abstract, intro item 5) do not mention 1472 and remain compatible. **The abstract needs no change for G4a.** It mentions neither 1472 nor the absolute class, and its sentence on compactification predictions ("conditional, falsifiable statements, not evidence") already covers Prediction `pred:absolute`.

New labels introduced: `rem:sevenwithdrawn` (W3) and `pred:absolute` (W11). No new bibliography key is needed: Basu is cited by arXiv number in W11, and keys Sen2016, DGPR2015, GomezMafra2013, GreenWen2019 exist. If preferred, add `@misc{Basu2015, author={A. Basu}, howpublished={arXiv:1510.01667}}` and an Apéry entry (R. Apéry, Astérisque 61 (1979) 11–13).

Suggested addition to `app-audits.tex` (after the strategy-audit subsection; no Old string):

> \subsection{Audit G4a} A fresh auditor agent audited the absolute nine-plane class (B9.1–B9.2) and the seven-field upper bound (\ev{work/audit-paper3-g4a/AUDIT-paper3-g4a.md}). Verdicts: absolute class (b) verified with corrections (Prediction~\ref{pred:absolute} is conditional, of the same kind as P6); seven-field upper bound (c) gap: the released bound 1472 has a proof gap (Remark~\ref{rem:sevenwithdrawn}), and the replacement bound 542 rests on the unverified premise (P3) of Proposition~\ref{prop:sevenbounds}, its finite certificates having been replayed.

### 5.2 Paper 3: Old/New (W1–W18) and the sec:absolute text

The `sec:absolute` placeholder text is **W11** (New). All Old strings are quoted from the snapshot `snapshots/paper3-src-20261120T0715Z/` (hashes in §7). Each occurs exactly once there and in the current `work/paper3/src/` (checked at 07:09Z and again at 07:22Z; the current sources are byte-identical to the snapshot). The list below is the verbatim output of `scripts/g4a_corrections.py`.

#### W1 (sec-seven.tex) — Supersedes the 1472 statement (and G2 C4).

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\(5\le\dim H^1_{\rm rigid}(7)\le1472\), and \(\dim L_7\ge5\).
```

New:

```latex
\(\dim L_7\ge5\), hence \(\dim H^1_{\rm rigid}(7)\ge5\). Under premises (P1)--(P5) below, \(\dim H^1_{\rm rigid}(7)\le542\), and therefore \(\dim\bigl(H^1_{\rm rigid}(7)/L_7\bigr)\le537\).
```

#### W2 (sec-seven.tex) — Replaces the status paragraph; supersedes G2 C4.

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\emph{Status.} The upper bound is \stL\ (B5), under the archive's stationary/physical comparison and Gram-extension premises: for every regular invariant seven-field cocycle, restriction to a fixed nondegenerate six-plane admits a regular primitive, and multiplying once by the six-momentum Gram determinant gives a global primitive; the exponent one is sharp. The lower bound comes from the exact rank five of the sextic lower-change columns on ten reads (\S\ref{sec:fill}); the strategy audit verified it, with the qualification that it holds in the receiving rigid group when the stationary transfer applies (P7). If the classical source itself survived modulo all compatible lower changes at seven fields, it would contribute a sixth direction. The known global rigid classes are all lower-change transports. In particular \(\dim(H^1_{\rm rigid}(7)/L_7)\) can be anywhere between zero and \(1467\) on present knowledge.
```

New:

```latex
\emph{Status.} The lower bound comes from the exact rank five of the sextic lower-change columns on ten reads (\S\ref{sec:fill}); the strategy audit verified it, with the qualification that it holds in the receiving rigid group when the stationary transfer applies (P7). If the classical source itself survived modulo all compatible lower changes at seven fields, it would contribute a sixth direction. The known global rigid classes are all lower-change transports.

The upper bound is \stL\ (B11), partially audited: audit G4a replayed all its finite certificates and its arithmetic, but did not verify premise (P3). It replaces the released bound \(1472\), whose proof has a gap (Remark~\ref{rem:sevenwithdrawn}). Let \(H\) and \(T\) be the leading angular-four/six and angular-two parts of the forbidden seven-field data on the five-plane, \(Y\subseteq H\oplus T\) the space of simultaneous leading forbidden values of admissible representatives (including their homogeneous changes), and \(C\subseteq Y\) the image of genuine homogeneous contacts. Rank--nullity for \(Y\to H\), with (P3) on its kernel, gives
\[
 \dim H^1_{\rm rigid}(7)\;\le\;\dim Y-\dim C+7\;\le\;(403+2231-1446)-653+7\;=\;542 .
\]
Here \(403\) and \(2231\) are ambient section counts; \(1446=38+736+672\) is the rank of the four-span rotation rows evaluated on values only (no derivative rows); \(653=19+126+119+228+161\) is the rank of five correctly graded contact families on their isolating reads (scalar angular six; label \(220\) angular four; label \(400\) with the second \(220\) combination; label \(422\) and label \(440\) angular two), block triangular by \(\mathrm{Sp}(6)\) labels and exact rational couplings, with nonzero diagonal minors at the primes \(1009\) and \(1013\) on common integral frames; and \(4+3\) are the raw positive-jet ceilings. The premises are: (P1) every source in the class admits a regular primitive on a fixed nondegenerate six-plane (archive); (P2) the five-plane section and Fourier-parity counts (archive); (P3) on the kernel of \(Y\to H\) the rotation rows vanish (new, track B; argued in prose by subtracting a rotation-averaged local eleven-dimensional primitive on the hard-pair chart; the invariance of the difference under the internal rotation \(B_{e_{01}+e_{23}}\) is asserted, not derived: it would follow from stabilizer equivariance of the fixed-six-plane primitive if that rotation lies in its stabilizer at split four-spans, or from a generation lemma for local closed objects, and neither is written out); (P4) the successive-jet and normality/Euler extension once all forbidden parts vanish (archive); (P5) the five families are genuine homogeneous weight-20 contacts (archived recipes; their physical spinor degree \(24\) was checked). Without (P3) the same ingredients give only \(\dim H^1_{\rm rigid}(7)\le 403+2231-653+7=1988\), which does not recover \(1472\). Under (P1)--(P5), \(\dim(H^1_{\rm rigid}(7)/L_7)\) lies between zero and \(537\). No single-Gram primitive is asserted.
```

#### W3 (sec-seven.tex) — Supersedes G2 C5. Adds the label rem:sevenwithdrawn used by W2, W18.

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
A sequence of sharper upper bounds (\(\le756,102,33,13\)) was put on hold by track B itself after it found an inconsistent rank count (2234 against 2231), and was not used in its final report; this self-correction is recorded in the steering log.
\end{remark}
```

New:

```latex
A sequence of sharper upper bounds (\(\le756,102,33,13\)) was put on hold by track B itself after it found an inconsistent rank count (first reported as \(2234\) against \(2231\); \(1461+779>2231\) in the final receipts). Its cause is the one described in Remark~\ref{rem:sevenwithdrawn}: rotation equations that are valid only on objects without high-angular parts were combined with contact ranks counted with unremoved high-angular values. The proofs of all four bounds are withdrawn. The inequality \(\le756\) follows again from Proposition~\ref{prop:sevenbounds} under (P1)--(P5); \(102\), \(33\) and \(13\) are unproved.
\end{remark}

\begin{remark}[the released bound \(1472\) has a gap]\label{rem:sevenwithdrawn}
The bound \(\dim H^1_{\rm rigid}(7)\le1472\) in the released archive (item \texttt{open-chi9} of \ev{I8/2-evidence/CLAIMS.yaml}; CHI9-SEVEN, \S5) was obtained as \(2234-762\). The angular-four/six part of the forbidden target was removed with a \(403\)-column family of lower-label contacts (\(258\) symmetric, \(126\) alternating, \(19\) scalar), leaving \(2231\) angular-two and three jet coordinates, from which \(761\) contact directions and one jet direction were subtracted. The argument is broken at two independent places (NOTE-9 check; track B, ALERT and B11; audit G4a).
(i) \emph{Grading.} The \(258\) symmetric columns have momentum weight \(22\), not \(20\). Each pairs two tensors of physical spinor degree ten and is dressed by two pair masses, so it has spinor degree \(28\) where weight \(20\) requires \(24\). Under a dilation of all physical spinors by \(\lambda\), every column scales by \(\lambda^{28}\) (checked on two published integral frames, with \(\lambda=2\) and \(\lambda=3\)). The \(258\)-square determinant certifies independence of weight-22 functions only.
(ii) \emph{Restoration.} Lower-label contacts cannot remove the high-angular parts of genuine hook contacts. At one rational split four-span an exact functional on three exterior coordinates vanishes on every value that the lower families can take there, with arbitrary coefficients, but not on a hook contact; it is nonzero on each of the \(204\) released hook columns. The subtraction of \(761\) presupposed that restoring the high-angular values leaves the hook reads unchanged.
The value \(1472\) is not known to be false. The archived single-Gram existence statement (a regular primitive after one multiplication by the six-momentum Gram determinant) and the 2,234-coordinate presentation of the seven-field system are unproved. No released theorem depends on them.
\end{remark}
```

#### W4 (sec-intro.tex) — Supersedes G2 C6.

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
19 & \(5\le\dim H^1_{\rm rigid}(7)\le1472\) & \ref{sec:sevenbounds} & lower bound: strategy audit, P7, under the stationary transfer; upper bound: single agent (B5) & \ev{REPORT-B-0005.md}; audit P7\\
```

New:

```latex
19 & \(5\le\dim H^1_{\rm rigid}(7)\); \(\le542\) under premises (P1)--(P5). The released bound \(1472\) has a proof gap & \ref{sec:sevenbounds} & lower bound: strategy audit, P7, under the stationary transfer; upper bound: single agent (B11), partially audited (G4a; premise (P3) unverified) & \ev{REPORT-B-0011.md}, \ev{ALERT.md}; \ev{work/note9-check/}; audit P7; audit G4a\\
```

#### W5 (sec-intro.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
10 & The released 262-observation separator does not survive on the absolute nine-plane & \ref{sec:absolute} & single agent (B9), independently reproduced in the strategy audit & \ev{NOTE-B-0009-4..5}; \ev{audit_plane_span.py}\\
```

New:

```latex
10 & The released 262-observation separator does not survive on the absolute nine-plane & \ref{sec:absolute} & single agent (B9, two contraction routines), independently reproduced in the strategy audit; determinant recomputed in audit G4a & \ev{NOTE-B-0009-4..5}; \ev{audit_plane_span.py}\\
```

#### W6 (sec-intro.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
11 & Absolute nine-plane class of \(O\) & \ref{sec:absolute} & open; B-0009 running (placeholder) & \ev{loop/two-loop-B/}\\
```

New:

```latex
11 & Absolute nine-plane class of \(O\): no direct classical decision; an absolute zero follows from perturbative type~II circle premises (Prediction~\ref{pred:absolute}) & \ref{sec:absolute} & direct: open; prediction: conditional (B9, single agent; premises classified in audit G4a) & \ev{REPORT-B-0009.md} \S\S B9.1--B9.2; NOTES B-0009-23..30\\
```

#### W7 (sec-classical.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
The one-circle string argument of \S\ref{sec:circle} predicts an absolute zero.
```

New:

```latex
The one-circle string argument of \S\ref{sec:circle} predicts an absolute zero, and so does a separate perturbative type~II argument (Prediction~\ref{pred:absolute}).
```

#### W8 (sec-classical.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
The strategy audit assembled the matrix independently (determinant \(13632\bmod65537\)) and confirmed the conclusion.
```

New:

```latex
The strategy audit assembled the matrix independently (determinant \(13632\bmod65537\)) and confirmed the conclusion. Track B's second contraction routine gives \(585\bmod1009\) and \(13632\bmod65537\), and audit G4a recomputed the determinant of the strategy audit's matrix. (The \(262\)-square minors in A19 concern ambient covariant families on the upper observations, a different statement.)
```

#### W9 (sec-classical.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\item A conditional existence argument for \(C_O\) through eleven slots uses standard perturbative type~II circle amplitudes at sixteen finite radii, their Ward identities and factorization, and Ap\'ery's theorem (NOTE-B-0009-30). It is a construction within those physical inputs, independent of the quantum CJS matching of \S\ref{sec:circle}, and is \stC.
```

New:

```latex
\item A conditional existence argument for \(C_O\) through eleven slots, from perturbative type~II circle amplitudes at sixteen finite radii: Prediction~\ref{pred:absolute} below.
```

#### W10 (sec-classical.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\paragraph{Interim notes since the strategy audit.} \stL\ (interim, as of 19 Nov 16:00Z; to be superseded by REPORT-B-0009)
```

New:

```latex
\paragraph{Further results of B-0009 (\S B9.3).} \stL\ (not covered by audit G4a)
```

#### W11 (sec-classical.tex) — Text for the sec:absolute placeholder (G4a.1 deliverable). Needs new bib entries? arXiv:1510.01667 (Basu) is cited by number; add a bib entry Basu2015 if preferred.

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\subsubsection*{Placeholder: outcome of B-0009.}
\noindent\fbox{\parbox{0.95\linewidth}{\small \textbf{[To be completed when REPORT-B-0009 is filed.]} Track B is deciding \(r_9[O]\) in the absolute nine-plane complex through eleven total slots (instruction INSTR-B-0009, issued 19 Nov 08:20Z; latest note NOTE-B-0009-35 at 15:31Z). State here: (a) the precise complex used (B9.1); (b) the verdict, either an exact absolute witness annihilating all plane boundaries, or an explicit plane primitive \(C_O\) with \(s_9C_O=r_9\pi_{11}O\), or undecided; (c) if zero, the degeneration rows \(N_9C_O\) modulo \(N_9\ker s_9\); (d) status (single agent until audited). If the verdict is a nonzero absolute witness, revise \S\ref{sec:torus} and the abstract: cancellation would then be excluded \emph{under the two-torus premises only}.}}
```

New:

```latex
\subsubsection*{Outcome of B-0009}
\emph{The complex} (B9.1). Fix a nondegenerate nine-plane \(H\) with orthogonal two-plane \(N\), complexified for rank calculations. Take the zero-mode BV algebra of CJS per unit internal area: every component of the metric (or vielbein), the three-form and the gravitino, the gauge and supersymmetry ghosts, the reducibility tower, the antifields and the source pairs, with all momenta, including those on ghosts and sources, restricted to \(H\). The component BV pairing is integrated per unit area and the cochains are taken modulo nine-dimensional tangential divergences. On these zero modes restriction commutes with the antibracket, so \(s_9=(r_9S_0,-)\) is a differential and \(o=r_9\pi_{11}(S_1,S_2)\) is a closed ghost-one source; the free data and the lower branch \(r_9S_1,r_9S_2\) are kept fixed. A plane cochain has ghost number zero and action weight twenty, is polynomial in the conserved tangential momenta with regular Taylor coefficients in the undifferentiated fields, contains no inverse masses or Gram determinants, may contract indices with the tangential and normal metrics and the other invariant tensors of the connected stabilizer \(\mathrm{Spin}(9)\times\mathrm{Spin}(2)\) (including the oriented area form of \(N\)), and is averaged over the simultaneous reversal of tangent and normal orientations. This realizes Definition~\ref{def:absrel}(1) through eleven total slots. It admits regular plane tensors with no common eleven-dimensional lift.

\emph{Verdict.} Undecided by direct classical computation: neither an absolute witness (a covector \(a\) with \(a\,s_9=0\) and \(a(o)\ne0\)) nor an explicit primitive has been found. Every combination of the released \(262\) observations fails as an absolute separator (item above). An absolute zero follows from perturbative string theory:

\begin{prediction}[absolute nine-plane zero from the type~II circle]\label{pred:absolute}
\stC\ (B9, single agent; NOTE-B-0009-23--30). Assume:
(S1) the tadpole-free perturbative type~II S-matrix of massless zero modes on a flat circle of radius \(r\), at zero flux, exists at sixteen finite nonexceptional radii, with physical Ward identities and unit-normalized tree factorization \cite{Sen2016};
(S2) at fixed \(r\) the gapped string and Kaluza--Klein states admit a low-energy expansion with the usual massless hard/soft decomposition, so that the coefficients of relative weight \(6,12,18\) are local up to ordinary massless tree poles;
(S3) complete physical amplitudes obey the geometric scalar soft identity with flat-background transport after kinematic reduction;
(S4) the lower physical data match the classical branch: the genus-one eight-derivative and genus-two and genus-three fourteen-derivative four-graviton radius profiles \(1+r^{-2}\), \(1+\tfrac53r^{-2}+r^{-4}\), \(1+r^{-6}\) (arXiv:1510.01667, \cite{DGPR2015}, \cite{GomezMafra2013}), the measured six-state normalizations of \S\ref{sec:sixparticle} (whose genus-three identification uses \cite{GreenWen2019}), and the seven- and eight-state flag and transverse uniqueness theorems.
Then there is a rational regular plane cochain \(C_O\) with \(s_9C_O=r_9\pi_{11}O\) through eleven total slots: \(r_9[O]=0\) absolutely.
\end{prediction}

\emph{Argument.} After clearing ordinary mass divisors, the genus-three weight-eighteen Ward and pole equations through ten waves form one finite rational system \(Tx(r)=b(r)\) whose matrix does not depend on \(r\); (S1)--(S2) make it solvable at each radius. By (S3)--(S4) and a constant-coefficient radial pencil at seven waves, \(b(r)\) is a combination of \(r^0\) and fifteen explicit powers between \(r^{-54}\) and \(r^{34}\). A rational filter on the radii \(2(17/16)^j\), \(0\le j\le15\), extracts the constant term, which in common units is \(u+\tfrac{2\zeta(3)}{189}v\), with \(u\) the classical tree data and \(v\) rational. Every rational left-null row of \(T\) kills it, so by Ap\'ery's theorem \(u\in\operatorname{im}T\) over \(\Q\). A depth and local-cohomology argument returns the regular physical contact, arity by arity, to an ordinary polynomial BV cochain; a \(12\times12\) Clifford minor equal to \(128\) removes the rigid Wess--Zumino parameters (NOTE-B-0009-23).

\emph{Status and scope.} This is a conditional prediction of the same kind as Prediction~\ref{pred:circle}, not evidence about \(r_9[O]\): it assumes that perturbative string theory exists with properties (S1)--(S3) and reproduces the classical lower data (S4), and it deduces the classical statement from that. Unlike Prediction~\ref{pred:circle}(3) it uses neither the compact quantum action principle nor a comparison of quantum CJS sources and measures with string theory. Audit G4a checked the arithmetic (filter weights and moments, the list of powers, the ratio \(2/189\)); the pencil exceptions have an independent replay in track B; the return step (NOTE-B-0009-23) and premises (S1)--(S4) were not audited. A single exact absolute witness would refute one of (S1)--(S4) or the return step. An absolute zero is what the two-torus premises permit under cancellation (Corollary~\ref{cor:torusexclusion}); if the prediction is true, the two-torus route cannot exclude cancellation, and the relative detector of Theorem~\ref{thm:detector} remains the discriminating test.

\emph{Degeneration rows} (B9.3; \stL, not audited). Conditional on Prediction~\ref{pred:absolute}, every coordinate of \(N_9C_O\) modulo \(N_9\ker s_9\) is an explicit ratio of determinants of the stacked matrix \([s_9;N_9;1]\); the full-size determinants have not been evaluated. One normalized projection, built from simple poles at external boost weight \(-2\) and zero transverse recoil on a fixed eight-plane, equals \(1\) on every primitive and \(0\) on \(\ker s_9\) (first item above).
```

#### W18 (sec-classical.tex) — Supersedes the G3a wording on 2234/1472 for this sentence.

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
The first global fallback, the seven-field system \(J_7u+U_7h=a_7\), has at most 2,234 coordinates and at most 1,472 conditions; it remains undecided because the archived regular Ward primitive was not serialized.
```

New:

```latex
The first global fallback, the seven-field system \(J_7u+U_7h=a_7\), remains undecided. Its released size estimate (at most 2,234 coordinates and 1,472 conditions) rests on an archived single-Gram construction with a gap (Remark~\ref{rem:sevenwithdrawn}); a replacement bound \(\dim H^1_{\rm rigid}(7)\le542\) holds under the premises of Proposition~\ref{prop:sevenbounds}.
```

#### W12 (sec-remains.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\item \emph{The absolute nine-plane class of \(O\)} (\S\ref{sec:absolute}). A purely classical computation. An absolute nonzero excludes cancellation under the two-torus premises (Corollary~\ref{cor:torusexclusion}) and falsifies the classical prediction of the circle chain. An absolute zero supplies a plane primitive whose degeneration rows are the cheapest classical input for the detector. In progress (B-0009).
```

New:

```latex
\item \emph{The absolute nine-plane class of \(O\)} (\S\ref{sec:absolute}). A purely classical computation, still undecided directly. An absolute nonzero would exclude cancellation under the two-torus premises (Corollary~\ref{cor:torusexclusion}) and would falsify both the classical prediction of the circle chain and Prediction~\ref{pred:absolute}. An absolute zero, which Prediction~\ref{pred:absolute} derives from perturbative type~II premises, would supply a plane primitive whose degeneration rows are the cheapest classical input for the detector; their determinantal formulas are known but have not been evaluated.
```

#### W13 (sec-remains.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
\item \emph{Seven-field completeness} (\S\ref{sec:completeness}). Either a discriminating seven-field read, which would be far cheaper than the detector, or a proof that the seven-field quotient cannot see \([O]\), which moves the first discriminating read to eight or more fields.
```

New:

```latex
\item \emph{Seven-field completeness} (\S\ref{sec:completeness}). Either a discriminating seven-field read, which would be far cheaper than the detector, or a proof that the seven-field quotient cannot see \([O]\), which moves the first discriminating read to eight or more fields. Separately, the upper bound of Proposition~\ref{prop:sevenbounds} rests on the unaudited premise (P3); an audit of (P3), or a repaired single-Gram construction, would make it a proved bound.
```

#### W14 (sec-conditional.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
This variant uses the one-circle compact QAP, the ordinary string-source identity, geometric matching and the rational form of the lower data, but no rationality of the eleven-dimensional two-loop prescription.
```

New:

```latex
This variant uses the one-circle compact QAP, the ordinary string-source identity, geometric matching and the rational form of the lower data, but no rationality of the eleven-dimensional two-loop prescription. A second route to the same classical statement, which uses only perturbative string amplitudes and no compact quantum action principle, is Prediction~\ref{pred:absolute}.
```

#### W15 (app-evidence.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
Absolute nine-plane (\S\ref{sec:absolute}) & NOTES B-0009-1..35 (interim) & \ev{audit_plane_contact.py}, \ev{audit_plane_span.py}; B9 scripts per note\\
```

New:

```latex
Absolute nine-plane (\S\ref{sec:absolute}, Pred.~\ref{pred:absolute}) & \ev{REPORT-B-0009.md}; NOTES B-0009-1..39; audit G4a (\ev{work/audit-paper3-g4a/AUDIT-paper3-g4a.md}) & \ev{audit_plane_contact.py}, \ev{audit_plane_span.py}; \ev{loop/two-loop-B/work/B9_verify.py} (\ev{--replay}); \ev{g4a_b9_checks.py}\\
```

#### W16 (app-evidence.tex)

Occurrences of Old: snapshot 1, current 1.

Old:

```latex
Seven-field bounds, fills (Prop.~\ref{prop:sevenbounds}, Thm.~\ref{thm:fill}) & \ev{REPORT-B-0005.md}, \ev{-0006.md}; \ev{REPORT-A-0010.md}, \ev{-0011.md}; audit P7 & \ev{A0011_nine.py}, \ev{A0011_ten.py}; \ev{verify_strategy.py}, \ev{verify_higher_row.py}; \ev{audit_higher_fill.py}\\
```

New:

```latex
Seven-field bounds, fills (Prop.~\ref{prop:sevenbounds}, Thm.~\ref{thm:fill}) & \ev{REPORT-B-0005.md}, \ev{-0006.md}, \ev{-0011.md}, \ev{-0012.md}, \ev{ALERT.md}; \ev{work/note9-check/REPORT-note9.md}; \ev{REPORT-A-0010.md}, \ev{-0011.md}; audit P7; audit G4a & \ev{A0011_nine.py}, \ev{A0011_ten.py}; \ev{verify_strategy.py}, \ev{verify_higher_row.py}; \ev{audit_higher_fill.py}; \ev{loop/two-loop-B/work/B11_verify.py}; \ev{g4a_b11_checks.py}, \ev{g4a_dilation.py}\\
```

### 5.3 Public claim `open-chi9` (for Urs; Urs decides)

Current text: "Decide χ₉, or the restricted condition sufficient for the two-loop detector. Two analyses (two-loop/chi9/CHI9.md; two-loop/chi9-seven/CHI9-SEVEN.md) reduce it to explicit polynomial Ward/BV lifting problems; the seven-field system J₇u + U₇h = a₇ (at most 2,234 coordinates, at most 1,472 conditions) remains undecided because the archived regular Ward primitive is not serialized. Needed only if the two-loop anomaly class is nonzero."

**Option A (recommended until (P3) is audited):**

> Decide χ₉, or the restricted condition sufficient for the two-loop detector. Two analyses (two-loop/chi9/CHI9.md; two-loop/chi9-seven/CHI9-SEVEN.md) reduce it to explicit polynomial Ward/BV lifting problems, beginning with the seven-field system J₇u + U₇h = a₇, which remains undecided. Correction (November 2026): the size estimate given here earlier (at most 2,234 coordinates, at most 1,472 conditions) rests on an archived single-Gram argument with a gap. A 258-column contact block in it has momentum weight 22 instead of 20, and its lower-label high-angular corrections cannot restore the hook contacts. The estimate is not known to be wrong, but it is not proved, and neither is the single-Gram primitive. A replacement bound is under audit. Needed only if the two-loop anomaly class is nonzero.

**Option B (if a number is to be published now):** replace "A replacement bound is under audit." by:

> A replacement argument by one agent, partially audited, gives dim H¹_rigid(7) ≤ 542. It uses the archived fixed-six-plane, section-count and normal-extension comparisons and one further local rotation step that has not yet been audited.

**Editorial erratum for `two-loop/chi9-seven/CHI9-SEVEN.md`** (to append to the existing editorial note):

> **Erratum (November 2026).** The statement in §5, "at most 2,234 forbidden coordinates and at most 1,472 remaining conditions under the archived extension hypotheses", is not proved. It relies on the archived single-Gram argument (output 20261108-163540Z), whose 403-column high-angular correction fails in two independent ways. First, the 258 symmetric columns (SYMMETRIC-CONTACT-BLOCK) have physical spinor degree 28, i.e. momentum weight 22 rather than 20; their 258-square determinant certifies weight-22 functions. Second, lower-label contacts cannot restore the high-angular parts of genuine hook contacts (exact pointwise certificate). The other rank certificates in notes/HIGH-ANGULAR-BLOCKS.md (126 alternating, 19 scalar, 340 hook, 418 quotient, 3 traces) remain valid as statements about the displayed functions, but their combination into 2,234 − 762 is not justified. The value 1,472 is not known to be false. The existence of a single-Gram primitive is unproved. [Option B sentence, if chosen.]

**Editorial erratum for `two-loop/chi9/CHI9.md`:**

> **Erratum (November 2026).** The seven-field size estimates in this report (at most 2,234 forbidden-jet coordinates, at least 762 attainable directions, at most 1,472 remaining conditions) and its use of the single-Gram record (a weight-32 primitive of ΔZ₇) are not proved; see the erratum in ../chi9-seven/CHI9-SEVEN.md. The verdict that the remaining problem is a polynomial lifting and compatibility problem is unaffected.

**`two-loop/README.md`, row `chi9/CHI9.md`:** replace "the seven-field fallback has at most 2,234 coordinates (at most 1,472 conditions after known contacts)" by "the released size estimate for the seven-field fallback (2,234 coordinates, 1,472 conditions) has a proof gap (erratum, November 2026)".

`two-loop/chi9-seven/notes/PROVENANCE-NOTES.md` line 9 and `two-loop/BRIEF-chi9-seven.md` line 11 are historical records. I would leave them unchanged and let the errata above govern.

---

## 6. Replay instructions

Device VM (Python 3.10, NumPy; no flint needed), from `I8-workspace/work/audit-paper3-g4a/`, with `W=<path to I8-workspace>`:

```
python3 -I scripts/g4a_b11_checks.py "$W" results/b11_checks.json                 # ~10 s
python3 -B scripts/g4a_dilation.py "$W" 18002 3 0 12   results/dilation_18002_x3_0_12.json    # ~15 s each
python3 -B scripts/g4a_dilation.py "$W" 18002 3 12 90  results/dilation_18002_x3_12_90.json
python3 -B scripts/g4a_dilation.py "$W" 18002 3 90 258 results/dilation_18002_x3_90_258.json
python3 -I scripts/g4a_degree_count.py   "$W" results/degree_count.json
python3 -I scripts/g4a_ambient_counts.py "$W" results/ambient_counts.json
python3 -I scripts/g4a_b9_checks.py      "$W" results/b9_checks.json
python3 -I scripts/g4a_corrections.py snapshots/paper3-src-20261120T0715Z ../paper3/src results/corrections.md
```

`g4a_dilation.py` imports the published primitives from `work/two-loop/chi9-seven/work/source` (as REBUILD-SYMMETRIC-CONTACTS.py does). It replaces flint's determinant with its own exact Bareiss elimination.

Replay of B's rotation-row value ranks (B's code, read-only copy). The labels 220, 310, 400 and the later block exceed the device VM's 45-second limit, so I ran them in the cloud workspace (Python 3.13, NumPy 2.5):

```
mkdir R && tar xzf scratch/replay-inputs.tgz -C R      # sha256 59d30df9…3f058; B5 code/data, B11-runtime, archive work, note9 scripts
sed -i "4s#.*#ARCH=Path('$PWD/R/archive/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work')#" \
    R/loop/two-loop-B/work/B11-runtime/B5_sixplane_11_sizes.py
export PYTHONDONTWRITEBYTECODE=1
python3 -B scripts/g4a_replay_prior_values.py R 110 4  results/replay_prior_110.json   # 72
python3 -B scripts/g4a_replay_prior_values.py R 220 12 results/replay_prior_220.json   # 482
python3 -B scripts/g4a_replay_prior_values.py R 310 12 results/replay_prior_310.json   # 112
python3 -B scripts/g4a_replay_prior_values.py R 400 12 results/replay_prior_400.json   # 70
python3 -B scripts/g4a_replay_scalar_later.py R scalar results/replay_scalar.json      # 38
python3 -B scripts/g4a_replay_scalar_later.py R later  results/replay_later.json       # 672 (~4 min)
```


---

## 7. Inputs and hashes (SHA-256)

**Paper-3 snapshot** (`snapshots/paper3-src-20261120T0715Z/`, copied 06:58Z; all Old strings quoted from it):

```
7bf4e70b857c7f796c9f66c41a6c9c5a72fe893448fa40e02410031f56ac5336  AUDIT-CORRECTIONS-QUEUE.md
70c50999f2e8b3c9d09d3d88230a95f229ccd35b47cf28a0b169a945dcc8451e  app-audits.tex
e5dd955974d46f076094e58f2dedf8b149ade570a4990baa4ded641453479349  app-conventions.tex
48b19471b943560d582c66cb9486e79cdfaa089cdb542807d59c33a6914ae298  app-evidence.tex
f39134ea08e8bb3122f26628acd44bf4cfb48ab08f43c2addd26871895ba9773  main.tex
6f37207ccd2e09a83f478fb4c7e30ee4121f450b3e8ffb63d2b6d57cbc5dc216  references.bib
e2e66e46d820d1bd68cb582260e26435b7583b262b513c4643b335161196ee39  sec-anomaly.tex
6547290faea83fa60a515841e732f16a51e625cb5bb487f9a68a189c7f4b840a  sec-classical.tex
593c2085676c9fab4dc078598faba6d2ba80a479ce3387910c0b9a091b03861a  sec-conditional.tex
42e7676c8244036461885a34b794994b4c8263669f1a1349d201feabe2fbb517  sec-equation.tex
bce42ce3d7d98b73c12bc6bffaba3377d17798ad753f6cfb18a3866a5ca58171  sec-intro.tex
7b46c52b24104a212baae256d9b45376b1c73d1705132dd7cb2590dc1bcd68aa  sec-provenance.tex
cd19d5cbc744c606f28a4d5df439b64e5d3b0b3f2768d4c114312fd23cffc643  sec-remains.tex
41365bd8cf3eeb0a99acceec21e50c6e5e1feb112d29af64b9d8563f9cd7a17e  sec-setting.tex
82136cdbc1001b4efd8efc488433556e2ef2adf09b097b83b7f13f66b727b567  sec-seven.tex
8de77e84796880f8e3e3faeb19d08b67a5559ce83cf907bdce52b5da7e09a0cd  sec-tests.tex
```

**Inputs read** (paths relative to `I8-workspace/`; `../I8/` is the public release; `results/input_hashes.txt`):

```
5c236f2c36be34b096ab8832dfc0bdfc1e7b14c8254ddd841539c5514e4c752b  work/audit-paper3-g4a/BRIEF-audit-paper3-g4a.md
7bf4e70b857c7f796c9f66c41a6c9c5a72fe893448fa40e02410031f56ac5336  work/paper3/AUDIT-CORRECTIONS-QUEUE.md
bc02bec7ee836a9f214ec30a70d4a5ec08b1ac625eb8b5267f43cd313f748fac  work/note9-check/REPORT-note9.md
8450c2ca3d53b4deb8170033b8250857b82989425d464e01325d8d4ffbae2543  loop/two-loop-B/outbox/ALERT.md
63de373954744d489a84ce257b394037bcfd70e3d788c15f98e97538507e2d20  loop/two-loop-B/outbox/REPORT-B-0011.md
2609875f73415cf6b941d9b4fa29b0a9a1aea05e2721172f9b6cdee0397092de  loop/two-loop-B/outbox/REPORT-B-0012.md
4801cdcd65fe4de29a4b962a18e0459f1f285ab22ad7e92e5a964776c4f4d5ad  loop/two-loop-B/outbox/NOTE-B-0011-1.md
4c9198145099c791e8f25e5d4f08d86c50d3d01688b7cb0f20839c9412c1a99d  loop/two-loop-B/outbox/NOTE-B-0011-2.md
6cf7e9cfdc51f2a92ba0bdfd52240276f6dd056e0ae33f9e3ab459fdff5cb990  loop/two-loop-B/outbox/NOTE-B-0011-3.md
1bdbd31522ed66560acdb88a9ce86e979feb372f89f48bf25be6b748d4ec2e56  loop/two-loop-B/outbox/NOTE-B-0011-4.md
46490c827e8cd9f5844f68e6e02722b21b08ea8a0fcf4158bcb117d8ecb4041c  loop/two-loop-B/outbox/NOTE-B-0011-5.md
1ea1a96c8436e67835c43973e6d71c9197d5c738f5384b60432791b792ee6721  loop/two-loop-B/outbox/REPORT-B-0009.md
2f6b748a3dd046c14b3abdd27010f4a40a6c6e51857554ab5006a472026431ff  loop/two-loop-B/outbox/NOTE-B-0009-23.md
ba06a5366f76226e6846c550df578920beebbdd2edb8cb095ca0d50db94ce995  loop/two-loop-B/outbox/NOTE-B-0009-24.md
01bb761cd393c42db595c981c8658bb4b4f7ff4a92b6cb211f9fad6b1a274a58  loop/two-loop-B/outbox/NOTE-B-0009-25.md
2c765d576df2286062e332ac4faedcb91a5cbd8c1d704a40d5cb4f885c5cdeac  loop/two-loop-B/outbox/NOTE-B-0009-26.md
9d0b9b637119ec7f7f89ef2ff95137501a0d885733566f66afcfc1bfa167f986  loop/two-loop-B/outbox/NOTE-B-0009-27.md
e95e70f12002ee85ae7a64e00b6c97eac16f94c91bcb6f03eac5a8c6600d0f59  loop/two-loop-B/outbox/NOTE-B-0009-28.md
74903465e80f8c18b809a33d8af3cbee4e914ab98c85b5f2903c5717278ad0d9  loop/two-loop-B/outbox/NOTE-B-0009-29.md
0c9eda8cf15068d27c99d3f3ac762b0bc3c1ea3737a0050f01ffae80c9ea805a  loop/two-loop-B/outbox/NOTE-B-0009-30.md
6562826c0e00bb20ba9b134b38d0ed65513fbbb298d1db87237b6e0dc8854f2e  loop/two-loop-B/outbox/NOTE-B-0009-5.md
98ab175fb6d91c56c2a10c434071d6a008713b8182752328046f6cdc11cf2632  loop/two-loop-A/outbox/REPORT-A-0019.md
d29bf6eeeb2d8a308a08401e7f4806b9d081e73d6b6b02a9056aadf21f17dde4  loop/two-loop-A/outbox/NOTE-A-0019-9.md
db26777ce894cec1e53ef21a377fcc315fab5e976a661cc917c1986300272aaa  work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md
4ca0dc805d7740d7ba746358b4673c476e9bee376a89f4a00078a0ed95203618  work/audit-two-loop-strategy/audit-plane-span.json.gz
add297d2436d6b261dc8c875ffcff1982f64b89c11ac50f68e2a2e0cdae782a8  loop/two-loop-B/work/B11-true-contacts-1009.json
f24b5713ffb2fbcac53cfa363308c30603640bfd927b8a477c8d404f33da604d  loop/two-loop-B/work/B11-true-contacts-1013.json
0de5251ff00f5ac77a6a11d341d16f1237ca6f59812cafe73677b70889dfcaa1  loop/two-loop-B/work/B11-true-matrices-1009.npz
cb7314615350ddb0ea6e255e03315ffd202ba2c64b3b17e8f239dcc3469d1495  loop/two-loop-B/work/B11-true-matrices-1013.npz
1fc3dfa6cd6ed2f5e0cec9902e15dc647beb08644e9cd81fffc6fb68e8038237  loop/two-loop-B/work/B11-geometry.json
11ca09fc40e97539d710529de209e2d975c86a26b84375554a31d4233b66eb82  loop/two-loop-B/work/B11-corrected-bound.json
0c5ab6482eff1c0bae9a181364cde78292dd8587788f5f24bbd26c33088235f7  loop/two-loop-B/work/B11-value-rank-prior.json
9017c2fbc1e640b391305939c0a1bbe01ae2d7385d7a4c9209a6aa9d0c7440eb  loop/two-loop-B/work/B11-value-rank-later.json
16e47bf1db205a9d77ca1d2bd8c805b96e489527b64f7566e5a70ddee8e0e601  loop/two-loop-B/work/B11-separator.json
0ff62274a91c307720f9dee8da38114f4362d803b2bdd1b6b530269f95e02f1a  loop/two-loop-B/work/B11-physical-hook.json
b5e7e17c18b371fe69fcd666e7ab2f3ecadbe54362fb724b293550142101de0d  loop/two-loop-B/work/B11-released-hook.json
1f2d6f6231b7a24327407e8969eca1dd01b10803fa51cb2dbe84f390f5711894  loop/two-loop-B/work/B11-homogeneity.json
83bab4fbae98120a70495a504011eccb05062649607476d4581f5c86f4f3c1f6  loop/two-loop-B/work/B11_bound.py
24512d37f172b1ff41aa9fa947874014e2a4d31ef6fb103c68ecea49f0dcddd2  loop/two-loop-B/work/B11_true_contacts.py
2ad2d6f4ee3f90c7b7397a6cae65a86a14b2c807adb102eccf52a4fdcb5ed18f  loop/two-loop-B/work/B11_value_rank.py
1a1cd99ca7ee592fa6025ef80b7240ca0b0045a3769fcc200af0927dd386f94b  loop/two-loop-B/work/B9-radius-filter.json
17d2301b98a65fca5405124517b161c89224c0fd1634e18fbed73a0d71a1f2f2  loop/two-loop-B/work/B9-contact-minor-recheck.json
c8f88f05b5ab3d21d23c640726e63641e02d7147fae2d24d766507975dfdb317  work/two-loop/chi9-seven/REBUILD-SYMMETRIC-CONTACTS.py
34ecc3ec8298fee87854d80b866c1219086800361a3727b7a08eb94b052f6ac3  work/two-loop/chi9-seven/SYMMETRIC-CONTACT-BLOCK.json
98182bdcdc876551267232f6c210df486e055d191b9bf1165c065adc6308f2d9  work/two-loop/chi9-seven/SCALAR-CONTACT-BLOCK.json
262525b9187f575b9f3e3a8bbf78e6fa9780b11e6c3faef3a6e6b68dadc608cf  work/two-loop/chi9-seven/ALTERNATING-CONTACT-BLOCK.json
f4cdbb4e690082f4a658d372f3c36ad07ac2147e4070b2c955a0defd5ea6a1b3  work/two-loop/chi9-seven/EXACT-ANGULAR-COUPLINGS.json
f93e82ef92bf3ad6d5eb173bab0aa4553b423370854573ba191f1ed3e984e1d2  work/two-loop/chi9-seven/HIGH-ANGULAR-BLOCKS.md
d4ea157bcc64e6a87440cd481feab57f7a1363acfa2c5a1a8bdc030cd974ec39  work/two-loop/chi9-seven/work/symmetric-contact-block/frame-18001.json
9f4b93353e50b682e8107ad83a0dce812b2e53f3580f60428bab9197a46edc4b  work/two-loop/chi9-seven/work/symmetric-contact-block/frame-18002.json
98e5b353a899ff9de921b564f5926aad27007ceb689548d7bff7a792d1d9d03f  work/two-loop/chi9-seven/work/source/seven-gram-obstruction-types.json
173df4ce95fe89172d11cbe9b19dfe62fd939aa8fcb257eb08339e512b013f40  work/two-loop/chi9-seven/work/source/seven-gram-angular-two-square.json
445d0d57c4a4eedf437cc288b6f4f88392995c28c62aef9baaea6bc347c93d14  archive/Codex/I8r13/research/outputs/I8-order3-20261108-153359Z-seven-wave-fixed-six-plane-certificate.md
287b515431b2b8c844a62f46e04a721d2ede1ac948f99def05fe34ae6f4f3728  archive/Codex/I8r13/research/outputs/I8-order3-20261108-154454Z-eleven-dimensional-gram-square-annihilator.md
5a0a65c9e456aed6fef7c52a9ded0d65e4767afd8396ae66b2d584072d6a1cf6  archive/Codex/I8r13/research/outputs/I8-order3-20261108-163540Z-eleven-dimensional-single-gram-annihilator.md
a2f393f7036f20acdd1ace71a4718e391032905348ce1bceea0154fdcfcb9604  archive/Codex/I8r13/research/outputs/I8-order3-20261108-185110Z-nine-function-hook-certificate.md
17d06eb0a090de85705b8f9bf753ae703ca2165fa3c44ba447e57daf8f64283f  archive/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work/seven-gram-leading-exact.json
32c175f7d8f7775a79242499b26021fe77aed39ed9d5b2cf3762dc66156e2fb2  archive/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work/seven-gram-even-fourier.json
9ba01d1968ef7647dd7d5fa4dc43a32c0e3f47713ea0a867f4665db97e41d584  ../I8/2-evidence/CLAIMS.yaml
1e036f7318545a71ad208b4edf2acc4b5f0fd430ce98da8ed834f02b2e318f54  ../I8/2-evidence/two-loop/chi9-seven/CHI9-SEVEN.md
4382c8b951c34f6622ed62584313ac0a7cabb89f7966b96abda30445b50965f9  ../I8/2-evidence/two-loop/chi9/CHI9.md
055b37795b9d6b283fbf513a12ca9ecf402fe4711f1fa9f106dddb22d9ff778b  ../I8/2-evidence/two-loop/README.md
f93e82ef92bf3ad6d5eb173bab0aa4553b423370854573ba191f1ed3e984e1d2  ../I8/2-evidence/two-loop/chi9-seven/notes/HIGH-ANGULAR-BLOCKS.md
```

**Audit scripts and outputs** (`results/audit_artifact_hashes.txt`, paths relative to this folder):

```
ecf9a6f21c665cf065bb8809f4722b2ece92f340e5c52576d33f92e492af8046  scripts/g4a_ambient_counts.py
fcc924ba630e5a560e057a1c4269c2cd3b4a3617607e06c7fcfe1c39450a6bdd  scripts/g4a_b11_checks.py
fcae39558cc0544866e399725f4e514775783c087eb8a0941d8383287884c818  scripts/g4a_b9_checks.py
ad97784d8f43b0ceda0630f976a69861375a9fe9c6c39e348318f9f323b419dd  scripts/g4a_corrections.py
fbdeed462c11f3c1a57f0fc07912a35b002a2906d45a06096b762833e1e63f03  scripts/g4a_degree_count.py
411d27eacf464523689c05636dee4149768b5724f891daeca0eae303ee01f58c  scripts/g4a_dilation.py
04d236687e56594e226e8ceb09752de842e47b31449ee08adb3067a11cd043c8  scripts/g4a_replay_prior_values.py
2795d3e2a0abb32f6310ce4147903df903686cb8acf29245755f318ea3e4f8fe  scripts/g4a_replay_scalar_later.py
b6e9939058bbee8df6a7ab9bc42198d8f073354266010357b1f7f8587a9fb764  results/ambient_counts.json
ecf722bf6d1e87a7e952e046853ac4c86113a5cbb5d59292d1aa3e638ae7942d  results/b11_checks.json
f5aea8a5020403fba06a08bdb330bb4ea96fc5809a6f4eb254ecf21714e24e13  results/b9_checks.json
13f7165c9fad905a0b1b602c3be6ac1e5aa77646dd7c66559d9f286c92929a1a  results/degree_count.json
550abdeab9f691e2efc9c62da6b610c1cbdcbae6453f5b67628d33ff4054e9a8  results/dilation_18002_x3_0_12.json
d0c1ac0abe3af6c27f2dbcb8f1a9023475c7e0226ca2a15cddfdc264b46915b3  results/dilation_18002_x3_12_90.json
6b935c62d6f26d468aff40a93650c047d676f4f5f4988a2eb7c0dbfd019addae  results/dilation_18002_x3_90_258.json
46d59c15c4c09c8a360668069cbcd12689c7af79feab99e1dff406c4d591fd94  results/replay_later.json
2d33407d1e128f04ef3ca039106a6febfe23cee7cb4a175710224ed54d8b1b28  results/replay_prior_110.json
e7bd4b196671169729d5cc20993fa4acad76d61e8a885ac0fb50b0273a2949a1  results/replay_prior_220.json
8021ae5a8b27b8664e9b58467812362a98f52a5fcabc2538a6bf7af351f8457a  results/replay_prior_310.json
231b378254d480445cb907e1c54a85819ca8cac368b1e6f11b199d92aaf5c6b7  results/replay_prior_400.json
97bdd3f148e1ca0986c420d5b0ee843532fea74ff614042cb3d53ce035a0e4e7  results/replay_scalar.json
59b87bbfe0468a5d5b2968cb46b82a0b2f2f54c6da5cc6d9dbc90b6559e26ebf  results/corrections.md
59d30df972fb271a3239fba2ce088c432d96b25380172f90c4971af6ad73f058  scratch/replay-inputs.tgz
49eec3289718dce0400eab660b22104668cc820fd89e03651b16e960c4b47d83  snapshots/paper3-src-20261120T0715Z/SHA256SUMS.txt
```

Literature: no PDFs were downloaded. Works cited by arXiv number: 1510.01667 (Basu), 1405.6226 (D'Hoker–Green–Pioline–Russo), 1308.6567 (Gomez–Mafra), 1904.13394 (Green–Wen), 1609.00459, 1607.08244, 1508.02481 (Sen), 1606.08171 (Michishita). B's receipts pin PDF hashes for the first three (`B9-radius-filter.json`). I did not check the cited equations against the papers.

---

## 8. Limits of this audit

- **(P3) is not verified.** It is the decisive step of the 542 bound. A proof would need the invariance lemma described in §3.2, or a different route to the rotation equations on ker(Y → H).
- Of B11's finite certificates, I recomputed the contact-block ranks and minors from B's stored modular matrices. I did not re-evaluate the five contact families from their recipes on fresh frames (only their degrees). The value ranks of the rotation rows are replays of B's code, not an independent implementation; the NOTE-9 checker had independently replayed 38 and 672.
- The isolating-read structure (label support, couplings) was checked at the level of representation theory and exact coupling arithmetic, not by evaluating the full 653-column matrix on all reads. B11 stores only the diagonal blocks.
- The fibre-model ingredients of the separator (hook components, lower seed rows) were not rederived. Two implementations (NOTE-9's and B's) agree up to a documented sign convention.
- G4a.1: the string premises (S1)–(S4), the radial pencils, the literature profiles and the return step of NOTE-B-0009-23 were classified, not audited. B9.3 was not examined.
- **Side effect outside my folder (cleaned up).** Two early device runs that imported the published chi9-seven modules (an import test and `g4a_dilation.py`, run without `-B`) wrote 26 Python bytecode files (`*.cpython-310.pyc`) into a new `work/two-loop/chi9-seven/work/source/__pycache__/`. After Urs approved deletion, I deleted those 26 files. The emptied `__pycache__` folder itself could not be removed (permission denied on rmdir) and can be deleted by hand. No other file outside `work/audit-paper3-g4a/` was created or changed. All later runs used `-B` / `PYTHONDONTWRITEBYTECODE=1` or the cloud copy. If you replay `g4a_dilation.py`, run it as `python3 -B`.
- Single auditor, no human review. About one hour of the six-hour budget was used. I stopped when the deliverable was complete; settling (P3) is a research task for track B or a follow-up audit, and the next step is to write out route (a) or (b) of §3.2 explicitly.
