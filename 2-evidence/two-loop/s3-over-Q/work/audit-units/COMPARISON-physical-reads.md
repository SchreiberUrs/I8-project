# Comparison: the four physical reads κ_W, E/geo, J, K_read (controller, 26 Nov 2026, 19:55Z)

**Assignments:** G2 (Opus, `standby-G2/inbox/ACTIVATE.md`) and physical-reads-F (Fable, PROMPT-physical-reads-fable.md), both 19:10Z, the same question, each blind to the other's folder.

**Seals verified (sha256 recomputed by the controller):**
- G2 `physical-reads-G2/outbox/REPORT-physical-reads-G2.md`: fcfbf6852ffc34c517719053e48c56e88d412547f2e561e019f43d62f95c8300 (19:35Z).
- F `physical-reads-F/outbox/REPORT-physical-reads-F.md`: 38f6fcec2a5d1a5e4dfe87b7505abb6d3aa2b416e75b57d8fdcf8f9328af4b59 (19:37Z).

**Both confirm all four reads; c is unchanged.**

| Read | Files | G2 | F | Note |
|---|---|---|---|---|
| κ_W | −1/4 | −1/4; magnitude 1/4 on all 64 splits | magnitude 1/4 on all 64 splits and at nonzero momentum; −1/4 in the graded convention | The sign is a convention and enters only as κ_W¹². |
| E | −1/2 | −1/2 (own √g R expansion) | −1/2 (√(−g)R and, separately, the ΓΓ density) | |
| geo | 2 | 2 (exact boundary certificate, rank 437) | 2 (own exact Gauss–Jordan, rank 437); G_unit = −1/4 on two new packets | |
| J | +1 | +1 (multivector orientation) | −1 with differential forms in the coordinate orientation, = −(file) | The same convention flips K_read. |
| K_read | −8βκ_seed | −8βκ_seed (bosonic contact, two packets, three random Z) | +8βκ in form orientation, = −8βκ in the files' | K_read/J = −8βκ in both conventions |

Both write their own read-out code, importing only the lifts and the free symbol from `insertion_map.py`. **Both are non-blind** (the file values were known); the independence is in the code and the method. Both show that c ∝ K_read³ κ_W¹² (geo/E)¹² / J (times the already-checked factors), so the intermediate convention signs cancel.

**Findings (documentation, not errors):**
1. The orientation convention is not stated. The files read 11-forms as raised (multivector) top coefficients. With differential forms in the stated coordinate orientation, J and K_read both flip. CONVENTIONS-units.md and stage 9 do not say this. A consumer mixing the two readings would flip the sign of c. (G2 §1, F §4)
2. Stage 6 still prints the superseded K₅ = +βκ_seed/4 and b_tw = −32βκ_seed. Stage 8 and CONVENTIONS have −βκ_seed/4 and +32βκ_seed. (G2 §6)

**Still open (from the two reports):**
- (i) The seed normalization behind K_read ("polarized, no 1/4!", unit seed det(a,h)·det Z·spectator sign) must equal the normalization of the classical quintic vertex behind P and C. c depends on it as a cube. (F §5, not checked.)
- (ii) The completion R_rem = 0 of the characteristic seed (stage 8 §§1–5) is reported, not re-derived. (G2 §3.5)
- (iii) Imported, not re-derived: the CS coefficient 1/6 (literature) and cubic cyclic transfer (stage 9 §2).

**Verdict:** the four physical reads are confirmed, **checked twice independently (non-blind, own code)**. The post-hoc magnitude 9/512 no longer rests on unchecked reads, except for items (i)–(iii). Follow-ups on (i) and (ii): G2 FOLLOWUP-001 and F FOLLOWUP-001.

## Update 20:55Z — follow-ups (i) seed normalization and (ii) completion R_rem = 0

**Seals verified (sha256 recomputed):**
- G2: REPORT-seed-normalization-G2.md b92593c4821b4962e0c5160cb7042158eb309cdd1ddee13e9c16a2f1cc606255 (20:20Z); REPORT-Rrem-partial-G2.md de8aa5844a87d623dd3dc24bd3436916bf0563aab710284bce71e2476a5662b4 (20:23Z).
- F: REPORT-seed-normalization-F.md b43f6592bfe46482ee0bc8e1d6bf3729238116c09c07b5fd23ec7787ee1ca651 (20:19Z); REPORT-Rrem-F.md a9e6dc201bdb8dc93cf9c9217598c5579c29f6fa2fea2507bbd062f116f87593 (20:23Z).

**(i) Seed normalization: both find f = 1 (consistent).** The quintic behind K₅ (π0's unit seed) and the one behind P (B's `c5`, char0's det-normalized block) are the same polynomial: det(a,h₁..h₄)·det(x_i·h_j). char0 writes it with a last, which is four transpositions and so the same sign. Neither carries a 4!, 1/4!, ½ or 1/16.
- Both verified that B's cochain conventions are CE-polarized. B(c₅,c₅) is the polarized ½{S₅,S₅} (35 sewings, the ½ cancels the double count), and the source B(c₅,c₇) + B(c₇,c₅) is the full {S₅,S₇}.
- Both verified that the curvature two-form is ½-normalized on both sides; otherwise c would move by 2¹².
- Both verified that the ½ in dG₇ = ½G₄² + βκX₈ comes from +CFF/6 and does not multiply X₈.
- F additionally checked the physical read equals 8·det·det·det X **in general position** (three random frames). F also re-derived the multiplier K₅³U⁴/(G⁵W) by rescaling: P scales as f³ under c₅ → f c₅.
- G2 notes: Gate A2's chain gives μα³ = −2α³ and π0's multiplier gives +2α³. The magnitudes are equal; the sign is the known ordinary-versus-twisted K₅ sign (Gate A2 (13) k = +κ/4 vs stage 8 K₅ = −βκ/4), settled in COMPARISON-sign FINAL and the classical-sign audits. Not new.

**(ii) R_rem = 0: partly re-derived by both, nothing contradicts it.**
- Checked by both: the twelve-source cancellation (for all values of L); the added μ summands vanish by spectator count; the attachment projection (degree (2,2,2,2)).
- I₂ = 0 on metric–metric packets: G2 checked it on three packets, including the P (spin) rows; F checked the Einstein rows.
- Mixed entry I₂(H,Y) = x⊗x: F checked the KH and KC rows; the spin rows are unchecked by both.
- Still **reported, replayed only**: §4 (vanishing of the local quartic class), §5 (rank 3 → 5, determinant −162), the CE minor 5669268480.

**Status:** all four reads confirmed twice. The normalization link to P is confirmed twice (f = 1). The completion R_rem = 0 is partly re-derived twice; the remainder is reported. c = +9/512 is unchanged (conditional as before).

## Update 21:25Z — FOLLOWUP-002 (rest of R_rem = 0)

**Seals verified:** G2 REPORT-Rrem-complete-G2.md dd25941d…2470 (21:03Z); F REPORT-Rrem-complete-F.md 1c2f7a64…1832 (21:08Z) and addendum 732e304e…7613 (21:10Z).

- **§4 weight count, re-derived by both:** exactly seven admissible r = 0 rows (the same seven), all excluded by the SL(5) count, and d > g for every r > 0. F found 28 admissible rows in total.
- **§5 rank, re-derived by F:** own implementation, 28 nonzero of 2187 assignments, rank 3, rank 5 with T₍₂₂₎ and T₍₄₎. The physical read −8T₍₂₂₎ + 8T₍₄₎ is not in the primitive span, so (−8, +8) is representative-independent. This is the coordinate-free content of the determinant −162.
- **CE exclusion, re-derived by F (addendum):** own CE differential on random fields. The two permutation-orbit symbols are closed; the four repeated-target columns have rank 4, so they are excluded. The opposite module sign gives no closed symbol, which fixes the convention. The specific minor 5669268480 is not reproduced (different random fields).
- **Still reported:**
  - the spin/P rows of the mixed I₂(H,Y) = x⊗x (neither agent);
  - shifted valence four;
  - the module and regularity facts (Caviglia);
  - the equivariant primitive;
  - that the §5 list exhausts all allowed quartic primitives.

**Status:** R_rem = 0 is supported, with its finite core now re-derived (weight table by two agents, rank and CE exclusion by one). The homological inputs and the mixed spin rows are reported. K_read and c are unchanged. FOLLOWUP-003 asks both agents for the mixed spin/P rows.

## Update 21:55Z — FOLLOWUP-003 (mixed spin/P rows): closed

**Seals verified:** G2 REPORT-Rrem-mixed-spin-G2.md 11596898…cc84 (21:28Z); F REPORT-Rrem-mixed-spin-F.md c7a3f877…0ac1 (21:35Z).

Both agents independently implemented the quadratic gravitino transformation (symmetric vielbein; flux terms (1/12)Γ_M F̸ − ¼(ι_M F)̸) and the cubic Maxwell term. On three packets each, eq. (2) Q₂(I₁u, I₁Y) + D I₂ = I₁ℓ₂ with I₂ = x⊗x holds **exactly in every row**:
- KH: cancels;
- KC: equals the lowering of 2ι_{h+p}F′; G2 gets −2, −2, −8;
- P: Flux(F′) − x·(x·Flux(F)) as stage 8 states;
- KP: absent on both sides.

Both find that the (H,u) spin-connection term vanishes for h·x = 0 and that Lorentz compensation does not enter at this order.

**Final status of the physical-reads line:**
- All four reads are confirmed twice.
- The seed normalization link is f = 1, confirmed twice.
- The completion R_rem = 0 is re-derived in its finite parts: source cancellation, I₂ table including the mixed spin rows, projection, the §4 weight table, the §5 rank and the CE exclusion. Each part was done by both agents, except the §5 rank and the CE exclusion, which F alone re-derived.
- **Reported only:** the homological inputs of stage 8 §4 (shifted valence four, module/regularity facts, the equivariant primitive) and the exhaustiveness of the §5 primitive list; also the CS coefficient 1/6 (literature) and cubic transfer.

c = +9/512 stands, conditional as before. G2 and F are done.

## Update 07:45Z — FOLLOWUP-004 (homological inputs of R_rem = 0)

**Seals verified:** F REPORT-Rrem-homological-F.md abf59648…5c99; G2 REPORT-Rrem-homological-G2.md 40ff2534…c3c9 (both about 06:20Z).

| Item | F (Fable) | G2 (Opus) |
|---|---|---|
| 1. Shifted valence four | not re-derived. One bookkeeping remark: the source-free Y means φ*B never enters the measured number | the logic re-derived as an argument; H_j(δ\|d) and the ghost-antifield weights reported |
| 2. Module facts and regularity | M_μ = R⁵/Rh, M_γ = ker(h·), M_b = k re-derived. Linear resolutions and regularities checked by exact ranks (d ≤ 7), with matching Hilbert functions; filter-regularity argued; Caviglia cited (literature) | checked by direct computation (exact linear algebra), plus standard arguments; Caviglia cited |
| 3. SL(5) volume-counting criterion | re-derived (FFT for SL(5), cited) | re-derived (the same route) |
| 4. Equivariant primitive | re-derived (Reynolds operator) | re-derived (Reynolds operator) |
| 5. §5 exhaustiveness | re-derived (argument) | re-derived (argument) |
| 6. §5 rank 3 → 5 and CE exclusion | (done earlier) | **checked independently**: 28 nonzero, rank 3 → 5; the read is −8T₍₂₂₎ + 8T₍₄₎; CE: permutation orbits closed, repeated-target rank 4, opposite sign rank 6 |

**Status:** R_rem = 0 is now re-derived by two agents in every finite and algebraic part. That includes the §5 rank and the CE exclusion, which now have two independent checks.

What remains is the classification input of item 1. It is H_j(δ|d) together with the weights of the undifferentiated ghost antifields: G2 re-derived the logic, and both rely on the literature (Cioroianu–Diaconu–Sararu) for the classification. Caviglia's corollary is a cited theorem.

c = +9/512 is unaffected. This line is complete.
