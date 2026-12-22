# REPORT-C-0008: SUSY Ward identity localizes the Ward word; the localized channel has no t⁻⁵ term on A's normal line (exact, two primes); erratum on b₀; A's own λ̄ is degenerate for A's kinematics

Track C, Claude worker, 20 Nov 2026, 18:46Z–19:55Z. Instruction: `inbox/INSTR-C-0008.md`. Plan: NOTE-C-0008-1. Interim: NOTE-C-0008-2 (erratum and localization).

Labels:
- **Proved:** a complete argument under the stated premises.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- Otherwise **conditional** or **heuristic**.

No third-party PDF was used.

## Verdicts (first)

**C8.1(a) SUSY localization: decisive and positive.**
1. *(proved; verified)* **The SUSY Ward identity of the regulated trace.**
   - The ingredients:
     - b, R and (λγ_abλ) graded-commute with the global supercharge q;
     - [q_ε, V(Ψ)] = V(q_εΨ);
     - in the regulator only rθ fails to commute, so [q_ε, e^{{Q,χ}}] = ±(ε·r)e^{{Q,χ}};
     - the θ-supertrace of a graded commutator vanishes.
   - Hence, **pointwise in (λ, λ̄)** and so for every t-Laurent coefficient:

     Ω(Q_{ε₁}⋯Q_{ε_k}X) = ±Ω^{[(ε₁·r)⋯(ε_k·r)]}(X).

     Here Q_ε = Σ_j q_ε^{(j)}, and the Q_ε anticommute because Σk_j = 0. The right side is the same chain with k extra r's at the closing point.
   - Checked exactly against brute force on Λ(θ) ⊗ Λ(r): legs at different momenta, D's, r-linear operators and the regulator, iterated up to 3 times. 28 nonzero agreements, 0 failures. The sign is (−1)^{k_r·iterations} (`C0008_susyward.py`).
2. *(proved)* **Consequence for the sector grading.**
   - The right side only sees sectors m ≤ 23 − k.
   - With the corrected capacities (item 4), m ≥ 4 on A's normal line and at generic points. So:
     - **Ω ∘ Q^{20} ≡ 0**;
     - **Ω ∘ Q^{19} is the m = 4 sector alone**, with all 23 r's from the integrand: no regulator θ's, no ω, and every D survives;
     - more generally, Ω ∘ Q^{23−m} brings in exactly the sectors ≤ m. That is a filtration of the Ward word by cost.
   - Iteration does not kill Ω on general leg configurations. The total supercharges generate an exterior algebra, and Λ^{≥16}V = V would force V = 0. So the reduction applies to the Q^k-descendant configurations, which form a proper subspace, and to them it applies exactly.
3. *(proved, elementary)* **Factorization of the localized channel.**
   - Every D survives, and the 9 + 23 D-rows saturate the 32 π's. So each c-number chain is (−1)^{n(n+1)/2}(−1)^{inv}·det[π-parts | U]·I_θ, checked against brute force for n = 2…6 (`C0008_factor.py`).
   - Hence Ω_loc(t) = I_θ(t)·S(t), with:
     - I_θ = ∫d³²θ Ψ₄Ψ₃Ψ₂Ψ₁Λ, which depends on the polarizations;
     - S(t) = Σ over the 55 m = 4 patterns × 4! r-assignments of the signed coefficients × det, which depends only on kinematics and geometry.
   - The ε-saturated r-assignment sign rule was checked by brute force (14 nonzero agreements, 0 failures).
   - *(proved)* I_θ vanishes for Q-closed Λ, by the C6 BRST argument (λ·∂ is acyclic on the product). So **both controls vanish identically**, and the channel is a functional of Λ modulo Q-exact.

**C8.1(b) symmetry channels: no useful reduction (negative), but a degeneracy of A's own fixture was found.**
- *(verified, exact over Q)* Stabilizers in so(11) (`C0008_stabilizer.py`):
  - stab(λ_C = e₀) has dimension 39 (the orbit is the 16-dimensional Cartan cone);
  - fixing also the normal direction e₇: 26;
  - fixing also λ̄ = e₃₁ + e₂₄: **11**;
  - with the five cut momenta fixed as well: **3**.
- At fixed kinematics the leg-dependence of the residue is constrained only by a 3-dimensional algebra. So symmetry gives no vanishing proof and no useful channel count.
- *(verified; proved as stated)* **Degeneracy of A's fixture.**
  - On A's line, (λγ_abλ) and A's (λ̄γ_abλ̄) are both supported on the directions {3, 4, 8, 9}. These are orthogonal to the span of all ten cut momenta (A's kinematics live in {0, 1, 2, 5, 6, 7}).
  - Hence M·k = 0 for every leg, and **R₀ ≡ 0 on every external and loop leg** at A's fixture.
  - There the m = 4 sector vanishes for this reason. The minimal sector is m = 10, a unique ω-free pattern (all b₀, R₁ on both sides), so Ω ∘ Q^{14} ≡ 0 and Ω ∘ Q^{13} = that pattern, at A's fixture.
  - A generic λ̄ removes the degeneracy.

**(R1):** not needed beyond item 1. The identity is the operator form of the r ↔ ∂_θ duality: the extra r's eat the regulator's θ's.

**C8.1(c) cost of the localized channel: well below the threshold.**
- 1320 c-number terms per t-point, at ≈ 1.5 s per t-point.
- An exact Laurent expansion at one prime takes about 3 minutes, against the threshold of 1 CPU-hour per t-point.

**C8.2: done for the localized channel. Clean zero at t⁻⁵ on A's normal line.**
- **Setting.**
  - Line: λ(t) = e₀ + te₇. At A's own λ̄ the channel vanishes identically, see C8.1(b).
  - λ̄: a generic integer pure spinor Γ(v)Γ(w)(e₃₁ + e₂₄), with v, w integer from seed 424242. Then η(t) = 38528·t exactly.
  - Kinematics: A's cut (`physical_gravitino_cut.momenta`).
  - Legs: the Gaussian q-vacua of C6, mapped to the external momenta by exact Pin frames (with an intermediate null vector where k₀·p = 0).
  - Λ = (w·λ)²(y₁θ)(y₂θ)(y₃θ)E(θ) at vertex V₀, an even ghost-2 field. E is the q-vacuum Gaussian of p₀, frozen at a cone point.
  - Insertions: ε's = the coordinate functions r^b, b ∉ A = {0, 1, 2, 3}.
  - Zero-mode factor: U(D) in C0005's x-basis. Separately, 1/det B with C0005's ω-slice.
- **Results** (`C0008_localized.py`; both primes; all interpolants verified at extra points):
  - S(t) has **only a simple pole** (t⁻¹ … t⁵), against a naive η⁻¹⁹.
  - I_θ(t) = O(t⁴), a polynomial of degree 10.
  - **Ω_loc = I_θ·S = O(t³), with no pole**, without the zero-mode factor.
  - det B has order exactly 7 at t = 0, as in C0005, so **Ω_loc/det B = O(t⁻⁴)**.
  - **The t⁻⁵ coefficient, and every more singular one, vanishes.** This holds for any ω-slice with ord det B = 7, and is insensitive to the global sign convention.
- **Controls** (8 t-points each, both primes): **Λ → q_vΨ₀ (physical, even)** and **Λ → QΛ′** give I_θ ≡ 0. An odd Λ vanishes by parity. With only one θ-insertion in Λ, the result is also 0: a SUSY selection rule, so three insertions are used.
- **Validation:**
  - the factorized evaluator agrees with the full Wick–Pfaffian supertrace (C0007 engine, n = 32, all θ-parts and contractions) on 12 random terms, including b₁ₐ pairs, at both primes (`C0008_validate_loc.py`);
  - the Gaussian legs equal the dense superfields.
- **Robustness** (first prime): the same orders (S ~ t⁻¹, I_θ ~ t⁴, Ω_loc ~ t³, /det B ~ t⁻⁴, no t⁻⁵ term) for
  - another insertion set A = {5, 9, 14, 20};
  - Λ at vertex V₂;
  - a second λ̄ (seed 777).

  | run (prime 1048573 unless noted) | λ̄ | A | Λ at | S·t²⁵ lowest power | I_θ lowest power | Ω_loc leading | /det B leading | t⁻ᵏ, k ≥ 5 | controls |
  |---|---|---|---|---|---|---|---|---|---|
  | default | seed 424242 | 0,1,2,3 | V₀ | 24 | 4 | t³ (1024412) | t⁻⁴ (776706) | none | 0, 0 |
  | default, prime 1200061 | seed 424242 | 0,1,2,3 | V₀ | 24 | 4 | t³ (984292) | t⁻⁴ (881165) | none | 0, 0 |
  | ε-set | seed 424242 | 5,9,14,20 | V₀ | 24 | 4 | t³ (87144) | t⁻⁴ (855277) | none | 0, 0 |
  | placement | seed 424242 | 0,1,2,3 | V₂ | 24 | 4 | t³ (331300) | t⁻⁴ (746307) | none | 0, 0 |
  | second λ̄ | seed 777 | 0,1,2,3 | V₀ | 24 | 4 | t³ (783125) | t⁻⁴ (925147) | none | 0, 0 |

  Internal consistency checks:
  - S(t) is identical for Λ at V₀ and at V₂: it depends on the momenta, not on the polarizations.
  - I_θ(t) is identical across λ̄ seeds and ε-sets: it does not involve λ̄ or r.
  - det B(t) changes with λ̄ but keeps order exactly 7.
- **Scope, precisely.**
  - One channel: the Ward word on Q^{19}-descendant leg configurations, which is the m = 4 sector.
  - One normal line, generic λ̄, the stated placements.
  - Pointwise: before the angular fibre Gr(2,5) and before the λ̄- and Cartan-locus integrations.
  - The bosonic measure factors are not included. They are smooth.
  - This is **not** the full Ward defect. Sectors m ≥ 5 enter through Ω ∘ Q^{18}, Ω ∘ Q^{17}, …

**C8.3 (stop rule): not triggered.** The localized channel costs minutes. The next filtration steps are priced in the draft.

## Erratum (internal; no released claim affected)
- REPORT-C-0005 C5.2 item 2 ("on A's line b₀'s D-vector lies in T_λ") is **withdrawn**.
  - It came from the upper-index M in `C0005_zeromodes.operator_saturation`.
  - With the verified b₀ (lowered M), each b₀ supplies one normal D^I on A's line, and the R₁ and b₁ₐ families reach all 9 normal directions (`C0008_capacity.py`).
- REPORT-C-0007's sector table (minimal m = 8; 1,138,405 patterns) is superseded. The corrected table for a generic fixture (`C0008_sectors.py`) is:

  | m | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16–23 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|---|
  | patterns | 55 | 401 | 2045 | 7400 | 21830 | 53055 | 110847 | 200215 | 318665 | 447825 | 561205 | 626498 | 2,304,212 in total |
  | ω-free | 55 | 401 | 1335 | 2695 | 3680 | 3570 | 2502 | 1260 | 445 | 105 | 15 | 1 | 0 |

  That is 4,654,253 patterns in total, of which 3,029,356 are ω-free c-number terms.

  REPORT-C-0007's conclusion that the full integrand cannot be enumerated still holds.

## Next-instruction draft (INSTR-C-0009)
> **C9.1 (robustness of the zero, ≈ 2 h).**
> - Vary all 5 placements of Λ, several Λ's, several ε-sets, and several generic λ̄.
> - Vary the normal direction over the angular fibre Gr(2,5): other decomposable normal vectors in place of e₇.
> - Then integrate the leading Laurent coefficient over the fibre as far as A0016's moments allow.
>
> Deliverable: whether the Q^{19}-channel has no t⁻⁵ term everywhere. Also: a structural reason for S ~ t⁻¹ and I_θ ~ t⁴, ideally a proof.
>
> **C9.2 (next filtration step, ≈ 0.5–1 CPU-day).** Ω ∘ Q^{18} covers m ≤ 5:
> - the m = 4 sector with one regulator Θ-row (cheap);
> - the m = 5 sector: 401 ω-free patterns × 5! assignments. Some of these have one D acting on a leg, so they are not factorized; use the Wick engine per term, ≈ 48k Pfaffians per t-point.
>
> Exact Laurent, one placement, two primes, with the controls.
>
> **C9.3 (canonical zero-mode measure).** Fix CK's det B normalization (ω-slice), so that the individual Laurent coefficients, not only their orders, are canonical.
>
> **C9.4 (fixture choice).** A's own λ̄ = e₃₁ + e₂₄ is degenerate for A's kinematics (R₀ ≡ 0). Decide whether the residue fixtures should move to generic λ̄, or whether A's fixture is intended (then the localized channel is the m = 10 pattern).

## Reproduction and hashes
All commands run from `two-loop-C/work/`. For the second prime: `P20=1200061 C6_PRIME=1200061 python <script> 1200061`. Modules: C0002–C0007 (in `work/`) and A's `physical_gravitino_cut` fixture.

| command | output | runtime |
|---|---|---|
| `python C0008_susyward.py [P]` | `C0008-susyward[-pP].json`: SUSY Ward identity against brute force, iterated (28 nonzero agreements, 0 failures, both primes) | 5 s |
| `python C0008_stabilizer.py` | `C0008-stabilizer.json`: stabilizer dimensions (exact over Q) | < 1 s |
| `python C0008_capacity.py` | `C0008-capacity.json`: erratum check (b₀, R₁, b₁ₐ normal D^I on A's line) | 4 s |
| `python C0008_factor.py [P]` | `C0008-factor[-pP].json`: factorization of saturated chains; ε-saturated r-sector signs (both primes, 0 mismatches) | 10 s |
| `python C0008_localized.py [P]` (env `LAMV`, `ASET`, `LBSEED`, `LBMODE`) | `C0008-localized*.json`: S(t), I_θ(t), det B(t), Laurent data, controls | ≈ 3.3 min |
| `python C0008_validate_loc.py [P]` | `C0008-validate-loc*.json`: factorized evaluator = Wick–Pfaffian engine, 12 terms | 20 s |
| `python C0008_sectors.py` | `C0008-sectors-corrected.json`: corrected pattern table | < 1 s |

Variation runs:
- `ASET=5,9,14,20 python C0008_localized.py` writes `C0008-localized-v0-A05091420-generic.json`.
- `LAMV=2 python …` writes `-v2-A00010203-generic`.
- `LBSEED=777 python …` writes `-v0-A00010203-generic-s777`.

The total compute for INSTR-C-0008, development included, was under 1 CPU-hour, always one process at a time.

File hashes (SHA-256) are in `work/C0008-manifest.json` (21 files; the manifest itself has SHA-256 1de6089ac76ea4c6b137e62dd1b688b5a3531a9ed4b3f1463162a6be763b2959). They were checked on the device after copying.
