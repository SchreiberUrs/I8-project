> **Editorial note (release, 18 Nov 2026).** This audit report was written in the private working tree. The proposed release subset it describes is distributed as `supplementary/order2-explicit/` (archives `public-core.zip`, `fww-polynomials.zip`, with `READER.md` and the hash catalogs). The corresponding claim is `O2-explicit-leading` in `CLAIMS.yaml`; the order-two paper was updated accordingly (section "Leading corrections and their normalization", paragraph "Certified values for unit anomaly"). The SHA-256 of this report as written by the auditor is 6e3b0f0de2f28f702bf1b64e6804e6b5674074cefd20bbeef67ab4bd286c1ad0 (see `release-sha256.txt`).

# Independent audit of the explicit order-two coefficients

| Claim | Verdict | Result and scope |
|---|---|---|
| C1 | **(a) Verified** | The historical standalone 19-term formula loses a factor of **54**. For the literal tensor in the specified representative and the unit vector-trace anomaly, the coefficient is **-1/98304**. The quartic compatibility test passes on the entire indicated obstruction space. |
| C2 | **(b) Verified with corrections to certificate provenance** | The leading cubic transport in the specified spinorial gauge quotient has **r = 1/108**. In physical units the coefficient of the stated 97-term cochain is **u = i/1327104**. I checked the older FDFDF evidence against v2 and replayed the final 110-parameter gradient basis. |
| C3 | **(a) Verified** | On seed 83001, the stated null-frame monomial reads of the 429 and 4290 hooks are **9736i/8019** and **-53392i/891**, respectively. |
| C4 | **(a) Verified** | At deformation order one on the polarized pure-gravity jet 100084, the identity-Clifford coefficient of H on leg E₂ is **477992125567/73635960006**, and **K = 0** in this sector. The four-form read is **4180172i/4403889** by differentiation. The seven-form read **64i** follows from Bianchi compatibility. |

I found no error affecting a mathematical claim of the released papers. The released leading-terms appendix already diagnoses the historical export and explicitly leaves the general transport open. The reviewed work supplies that transport at the stated field degree. The order in the paper's title and the deformation order of the dimension-one example are different.

## C1. Fixing the coefficient twice

I used the public integer coefficient list and the rational field/curl input in `cubic19.json` and `secondary_witness_independent.json`. The unit here is I₈ = trᵥ(R⁴) − ¼(trᵥ(R²))². In `audit-tools/witness.py` the 32-dimensional Clifford generators act on an exterior-algebra basis with five bits. I constructed the curvature endomorphisms, their Ricci and flux commutator contributions to the curl variation, the bilinears and all contractions independently of the descent code. The metric is diagonal with signs alternating +,- through index 9 and + on index 10. The pure test spinor is e0+e7. The curl and its variation satisfy the gamma trace. The quartic trace gradient vanishes at the witness. The orbit generator sends the flux to the specified variation and its transpose kills the freedom in the quartic primitive at this read. Thus the stripped quartic derivative is zero even allowing the kernel of the first equation.

For the characteristic trace, write L = 4R³ − tr(R²)R. The read of -6 tr(LB) on leg 8 is 768. Differentiating the two ordered odd curl factors of Z gives opposite signs. After division by the curl denominator and the integer derivative scale, the 19 contributions on the same leg, in export order, are

```text
0, 16/9, 2/9, 0, 0, 50/9, -80/27, 16/9, 128/27,
-16/9, 64/27, 32/9, -20/3, 80/27, -8/9, -32/27,
160/27, -32/27, 0.
```

They sum to 128/9, so 768/(128/9) = 54. Restoring c₀⁴/6⁴ with c0 = i/8 gives the physical characteristic read 1/6912. The totalized spinor derivative of EᵃZₐ carries a minus sign. Hence -a(128/9) = 1/6912 and **a = -c₀⁴/24 = -1/98304**. The three hash-identified excerpts in `normalization-history.txt` give a second account of the discrepancy. The exporter divides its fitted coefficients by 54, while the source assembly retains 17280/320 = 54. The literal JSON still prints the historical standalone rule. I used its ordered terms as data. The surviving excerpts suffice for the provenance comparison, and the physical computation is independent of access to the lost exporter. I also reran the published `seven_cubic.py` and `confirm_signed_witness.py`. They reproduce 128/9 on legs 8 and 9 and a residual of 6784/9 when the standalone formula is used on leg 8.

A single witness fixes a necessary coefficient for this cubic representative. The additional existence test uses the general quartic source. In the reduced signs used by the archive its obstruction is
`-QK_compact - I8_17 + 54 QZ - Σ β_j Q C_j`.
There are 26 independent quartic primitive directions. I verified the augmented two-field rational system has 275 rows and rank 27 when the multiplier of QZ is also free. Substitution of the frozen 26 coefficients and 54 satisfies every row. The coefficients and contraction patterns in their original order are in `quartic26-two-field-fit.json`.

Closure precedes the obstruction calculation. The matrix identity Q R̄₀₂ = 6 τ B₁₁ is linear and equivariant in the irreducible gamma-traceless curl. Vanishing on a nonzero highest-weight generator gives vanishing on its full 1408-dimensional module. Differentiating the characteristic trace then gives QI₀₈ + τI₁₇ = 0. The Ward replay checks the matrix polynomial and the Clifford/metric root action. The rank test is made in H1 after this closure gate.

I replayed **all 40,804 entries** of the 202 x 202 Cartan minor from its contraction patterns and v6 fields, using the alternative join order. Of these, 9,165 entries are nonzero, with determinant 1542386070 modulo 2147483629. Independently of the cached zero booleans, I reconstructed the 202 selected fluxes and curls and reran their rational characteristic, cubic and primitive variations. All 202 exact residuals vanish, including the final field at index 717. The cycle uses the lower vector leg 6. At the reference spinor its membrane insertion selects leg 8, and the saved dual coframe source entry is ξ⁷. The explicit association matters when comparing these rows. The raw-source calculation uses the reviewed field operators, while the signed witness and character calculations above use independent code.

## Why the finite certificates imply identities

Let V denote the finite-dimensional space of equivariant classes at the fixed field multidegree. Each chosen field and rational pure spinor defines a linear evaluation on V. Torsion boundaries contain a translation quadric and vanish there. The first-lift and quartic columns are cycles, including membrane contractions and their indicated equivariant Casimir transforms. The scalar columns live in the cone quotient. The homotopies also have to define a single covariant map of the field inputs. In the first lift the exact solver starts in the range of τ* and applies polynomials in τ*τ. A solution there is unique, as the compact Fischer metric makes that range orthogonal to ker τ. In the scalar step the fixed operator is ττ* + μμ*. The scalar and boundary are read using its two adjoints, followed by exact substitution. Different successful inverse polynomials on individual fields implement these same sections. Spectator-spinor splitting is linear in the untouched spinor. If d such columns have a nonsingular d x d evaluation minor and the character gives dim V = d, the evaluation has zero kernel on V. Consequently an admissible source class that vanishes **over the rationals on those same rows** is zero. No assumption of global injectivity of restriction to the cone is required.

The rank calculations use the rational split model of the Clifford algebra. Extending scalars to the complex numbers preserves the ranks. The physical imaginary factors enter in the component-unit conversion.

I verified the prime 2147483629 and recomputed determinants in its residue field. Reduction only supplies a nonzero rational minor. The tested contraction rules use integer field data, inverse Witt metric factors of 2, antisymmetrizers and fixed rational projectors with good reduction at this prime. Rational values and gauge coefficients were kept exact in the zero tests. I checked the 128 pure spinors against all eleven translation quadrics, matched their reduction to each matrix, and associated the selected field, spinor and vector coordinates with the zero evidence. The DF first-lift certificate uses the first 38 points of this sequence and a restricted 88-row minor. I reconstructed the constrained input jets on the selected seeds in all nine first-lift and source sectors. I also replayed every retained raw or Casimir first-lift column and recomputed the literal 12 QZ vectors from the fields at all 21 + 47 + 18 selected pairs. In particular the FWρ certificate can be repeated from its seeds without any expanded connecting polynomial: 40 explicit cycle columns, a rank-40 minor and 231 exact zero components on its 21 selected field/spinor pairs. On a selected first-lift field/spinor pair the actual source vanishes in all eleven components, so the dual permutation between the two vector conventions is harmless there.

I computed the characters using Weyl orbits and Freudenthal multiplicities, Adams operations for the bosonic symmetric and fermionic exterior powers, and a signed Weyl alternation. The doubled orthogonal B5 highest weights for F, W, DF, ρ, Dρ and DW are respectively (2,2,2,2,0), (4,4,0,0,0), (4,2,2,2,0), (3,3,1,1,1), (5,3,1,1,1) and (6,4,0,0,0). Their dimensions are 330, 1144, 3003, 1408, 10240 and 7150. These modules impose the trace and on-shell differential constraints. Two equal bosonic factors are polarized symmetrically and two equal curls antisymmetrically.

For the cone A the degree-n components have doubled highest weights (n,n,k,k,k) for k from n down to 0 or 1 in steps of two. I used the released Koszul facts H₂ = μA, with μ of total degree 6, and Hₚ = 0 for p > 2. Subtracting the alternating Koszul chain character from Aₙ + Aₙ₋₆ gives H₁ in degree n. The chain in exterior degree p is ΛᵖV ⊗ Symⁿ⁻²ᵖ S. I checked the result weight by weight in degrees eight and nine. In degree nine H₁ has summands (7,5,k,k,k) for k = 1,3,5. In degree eight they are (6,4,k,k,k) for k = 0,2,4. Thus the first-lift and corrected quartic tests use the obstruction quotient. The scalar source tests use A₄, and the parameter tests use A₃.

| Obstruction sector | Character contributions | Dimension | Determinant mod p | Selected field/spinor pairs |
|---|---|---:|---:|---:|
| FWρ | 25 + 15 + 0 | 40 | 2115795226 | 21 |
| F(DF)ρ | 47 + 39 + 2 | 88 | 364948431 | 47 |
| Λ³ρ | 19 + 12 + 0 | 31 | 260176364 | 18 |
| Sym³(F) ⊗ ρ | 90 + 102 + 10 | 202 | 1542386070 | 202 fields at the fixed reference spinor |

The Sym⁴(F) multiplicity for free quartic primitives is 26 = 3 + 19 + 4. An independently verified rank-27 augmented system also certifies independence of its 26 variation columns. The larger total-degree characters and their decompositions are reproduced by `characters.py` and `koszul_characters.py`.

## C2. Existence, uniqueness and units

The relation tested is c_red = r c★_red + Q_red λ in the torsion quotient at leading cubic field degree. The two successive torsion inversions use compatible primitives. The membrane isomorphism identifies the two-vector cohomology with the scalar cone. From the descent differential, the resulting connecting class is spinorially closed. With r nonzero, the verified transport then implies closure of this candidate class. Earlier incomplete direct closure searches are not used as proof gates.

| Scalar source | A4 multiplicities | Dimension = rank | Determinant mod p | Exact comparisons | Nonzero on both sides |
|---|---|---:|---:|---:|---:|
| FWW | 0 + 8 + 6 | 14 | 935932644 | 512 | 475 |
| FW(DF) | 6 + 44 + 4 | 54 | 1912309602 | 384 | 374 |
| F(DF)² | 13 + 55 + 20 | 88 | 2069021817 | 768 | 722 |
| ρ²W | 5 + 47 + 18 | 70 | 911456181 | 896 | 815 |
| ρ²DF | 21 + 118 + 31 | 170 | 1217529373 | 896 | 851 |
| FρDρ | 25 + 152 + 41 | 218 | 119854776 | 1536 | 1517 |

I evaluated the saved rational scalars divided by 12 and the frozen v2 gauge/candidate combination independently at every one of these **4,992** points over 39 field fixtures. Every minor row is among the exact comparisons. I also reran the raw source-basis evaluators for FWDF, the 21 direct FDFDF columns, and the three fermionic sectors. The other 67 FDFDF columns were reconstructed from the gauge evaluations at the selected rows. No fit was performed in these comparisons.

Two further cubic sectors, F²DW and F²D²F, vanish by multidegree. Apply Q twice or the vector derivative once to Fρρ. At linear order QF gives ρ, Qρ gives W or DF, and QW and QDF give Dρ. The algebraic torsion inverses preserve field multidegree. The candidate has only ρ²DF and FρDρ. The active frozen gauges are F(DF)ρ, FWρ and Λ³ρ. An F²Dρ gauge could produce the disputed sectors, but its frozen coordinates vanish. This establishes absence in the transport equation at the specified field degree.

**Independent complete FWW certificate.** I froze the field arrays for seeds 1100000, 1100001, 1100002 and 41000000 and checked flux antisymmetry, Weyl symmetry, Bianchi and trace identities. From three sparse field tensors, an independently implemented Clifford exterior product and both Weyl polarizations, I reconstructed all 196 minor entries over Q. The exact determinant in the recorded ordering is

```text
-1431414457706477442811251721345969809450591627264427751604989335748011399753060491022904856942969613957694718850252020163257827328.
```

It reduces to 935932644. I separately rebuilt the differentiated FW gauge table from the Weyl and flux tensors using explicit Clifford products and rational inverse-metric factors. All 39 potentially active columns agree on all four fields and all 128 points. The remaining 184 columns vanish by field support. The 512 rational source comparisons include 475 nonzero equalities. On all four fields I also pulled the diagonal Clifford translation and membrane quadrics into the ξ coframe and checked the saved first lift, its spectator collapse, torsion closure and the scalar-plus-boundary decomposition coefficientwise. The independent ordered double variation of the 19 terms agrees with a nonzero off-cone source read on each of the four fields. The candidate is zero in FWW, so this certificate proves transport in that sector and requires the other sectors and detector to determine r.

**Detector.** The four gauge parameter multiplicities are 110 for F(DF)ρ, 39 for FWρ, 43 for Λ³ρ and 31 for Sym²(F)Dρ. Their sum is 223. I checked the reference pure spinor and the admissibility of the field inputs, then reevaluated all 110 + 39 + 43 + 31 retained parameter patterns. Every integer column matches its archived array. I checked all four ranks and reproduced the exact integer pivot determinants for the last three families. The legacy dense contraction routine uses binary64 only for integral intermediates whose products and partial sums are bounded below 2⁵². No tolerance is used. The dimension is that of the parameter domain. The rank of its derivative on a particular sample can be lower. I grouped the 162 entries of the dual over 40 field/sector pairs. For each quartic spinor weight block I projected directly off the span of the translation quadrics times quadratic monomials, using the occupation-factorial Gram matrix. This avoids the reviewed spectral projector. The dual annihilates **every one of the 223 gauge columns** over Q. Its value on c_red is 598016/75 and on c★_red is 21528576/25. Their ratio is exactly **1/108**. The nonzero candidate pairing gives uniqueness modulo the entire specified gauge image, in addition to the existence proved by the six sector identities.

**Unit conversion.** Set t₀ = −i/8 and c₀ = i/8. The Weyl part of Qρ is Wmat/2 and the flux rule carries the physical factor t₀. Therefore ρ_red = √t₀ ρ_phys and Q_phys = √t₀ Q_red, with the same substitution for differentiated curls. The literal Z has two curls, so h₁₆,phys = (a/t₀)Z_red. From τ_phys = t₀τ the first lift is h₂₅,phys = a H_red/(t₀√t₀). The combination of vector and spinorial derivatives then carries a/t₀. Dividing by the physical membrane c₀μ gives c_phys = a c_red/(t₀c₀) modulo the torsion boundary. Both sectors of c★ have two curls, hence c★_red = t₀ c★_phys. This cancels t₀ and the branch of its square root and gives **u = (a/c₀)r = ir/12288 = i/1327104**. The detector had already divided the stored scalar by 12.

## C3 and C4. Component calculations

For C3 the output frame is θ = PηE, with five successive two-dimensional P blocks having rows (1,1), (1,-1), and P10,10 = 1. The spinor indices are zero-based. To check the reported hook projection, I reran the 97-term cochain descent to the actual W²DF source and its solution, comparing every saved source, torsion and g22 coefficient. For a separate check of the projection, I started with the unprojected torsion on seed 83001, converted to the diagonal frame and expanded the rank-two and rank-five Clifford pieces. I removed the metric trace and total antisymmetrization there, then converted back. This direct tensor calculation reproduced every saved hook entry (12 and 20). An off-diagonal commuting monomial coefficient includes both matrix entries.

| Projected polynomial read on seed 83001 | Unscaled t★ | Physical coefficient per u | Unit anomaly |
|---|---:|---:|---:|
| [s₂s₂₇](Π₄₂₉t)¹ | -623104/99 | 159514624/99 | 9736i/8019 |
| [s₇s₂₃](Π₄₂₉₀t)⁰ | 3417088/11 | -874774528/11 | -53392i/891 |

The stored system uses 4μ and the sign appropriate to its stored +Qb source. In the physical totalized differential Q(θᵃbₐ) = −θᵃQbₐ. The resulting factor on t★ is -256u. These numbers are reads of the hook-valued polynomials in the indicated frame and cochain gauge. They do not fix representation-basis coefficients independently of those choices.

For C4 the polarization is W_A W_B ∇W_C. I checked both Weyl tensors and the differential Weyl tensor, with respectively 64, 64 and 128 nonzero entries, against the algebraic Weyl, differential Bianchi and divergence relations. Take fixed intrinsic body f = ρ = 0 and conventional V20 = 0. The lowest candidate is quartic in the odd normal coordinate. From the Weyl tensors I independently built the curvature actions, odd flux integral and two exterior-degree-four restrictions of all 97 candidate terms. At the commuting test spinor specified in `theta_slice.py`, the stored-index blades (32,55,60,63) and (33,43,52,53) give 8028291072 and -13897826304. These are intermediate reduced values. On a pure spinor and on an off-cone spinor I also checked the full exterior-coordinate first-lift and next hook/four-form equations from the saved tensors. The successive four-form slots have odd degrees 3, 2 and 1. This selects b14 = -Q g31 on this body polarization. The minimum compact Fischer section fixes the dimension-half ambiguity. The compact metric replay passed all 50 root-adjoint checks. The next Spencer and four-form equations have exact rank 312 on the supported 312-column block. They determine H from the actual four-form data. I reran the dimension-half and mixed systems from their lower inputs, including the final physical-symbol calculation.

I differentiated the ζ-linear g31, including the exterior coframe sign, and transformed all 420 resulting null-frame coefficients to 1,640 diagonal-frame coefficients. The physical factor is -64u on b14,red. Its E⁰E²E⁶ s₉s₃₁ coefficient is **4180172i/4403889**. For H the factor is 256u/t0 = 2048iu. I reconstructed the endomorphisms from the reduced solution and checked them against all 88 physical Clifford coordinates. The identity coefficient is tr(H_E₂)/32 = **477992125567/73635960006**.

A natural seven-form in this polarization would give a map Λ⁷V → Sym²(W) ⊗ DW. The Λ⁷V ≅ Λ⁴V multiplicity is zero. Thus K vanishes here. Given the compatible seven-form descent, b17 = -L7H follows. Its E⁰E²E³E⁴E⁵E⁶ s₉s₂₉ coefficient is **64i**. The consolidated replay checked the full rank-five symbol (5,472 nonzero coefficients) and the rank-two symbol. The eight nonzero 11-column joint-inverse blocks recover the supplied pair (H,0). That last substitution checks consistency using the same inferred b17. A direct h61/h52 derivative and an intrinsic deformation-order-two mixed-torsion example remain open.

## Corrections to provenance and replay scope

1. The 185-rank fit failed a held-out fermionic field. The 187-rank v2 fit used 1,462 rows, adding nonzero ρ³ gauge coordinates 149 and 151 and keeping r unchanged. The original FDFDF sector producer explicitly reads the earlier fit. Its numerical conclusion survives because this change has no FDFDF component. I also tested all 768 comparisons against v2 directly. A release description should say that the final identity was **checked with v2 in every sector**. It should not say that every historical sector file was originally produced with v2.
2. The consolidated command is a replay of completed data. It does not independently construct all minors, source fields or the full detector. In particular the original completion manifest omits the detector covector, 34 of its 36 scalar inputs, 38 of its 40 full gauge tables and all four parameter NPZ arrays. All 36 original detector source hashes do match the reviewed inventory. My package supplies these and a fresh detector replay. The original quartic certification reused a verified 201 x 201 prefix plus 403 new entries. My audit replayed the full square.
3. The released leading-terms appendix, especially lines 34-52 and 74-91, already distinguishes the necessary signed witness, the then-open transport, the normalized hook response per u and the joint symbol. The general leading-cubic calculation fills that documented gap. The original appendix's finite proof for the eleven-form primitive and its independent amplitude calculation are unaffected. The public lower-descent tree matches all 82 frozen input copies. In the working replay, 79 of 82 still have the same bytes. Two result JSONs differ only in timing; the changed `actual_cubic_first_lift.py` implements a streaming sparse join over the same nonzero tensor assignments. The join cross-check reproduced the ordered assignments and values on all 120 test cases.
4. The public `gradient_scalar_gauge_replay.json` is a passing receipt for **104** parameters. The retained `gradient_scalar_gauge_probe.json` and its array contain **110**, with sampled image rank 67. The older receipt cannot establish the final domain count. The fresh direct replay returned 110 domain columns and sampled image rank 67, matching the retained arrays and the independent domain character. The sampled image count has a separate meaning.
5. Reports that include wall time or run timestamps have different SHA-256 values after a successful rerun. Compare frozen **input bytes** to their hashes and fresh **mathematical outputs** as exact data. The frozen historical report hash is `dfa5194be562c9635aaadda410db682686b617d9524d6811fa0b4f8bd948d7cc`. The released appendix hash is `3c327c3bea03626f346a58d2258a5348446b83bcf1478d454c87e8abff818593`.

## Public release and replay

The accompanying `READER.md` gives the clean-environment commands. Distribute this report, `public-core.zip`, `fww-polynomials.zip` plus `private-audit-sha256.json` and `release-sha256.txt` together. The proposed files are local audit outputs. No public release file has been changed.

The two archives total **169,818,061 bytes**. With the report, detached hashes and private-audit hash catalog the proposal stays below **170 MB** (decimal).

| Proposed archive | Bytes | SHA-256 |
|---|---:|---|
| `public-core.zip` | 69,441,857 | `1c324004eecfe3fe0169f60a5b5e440bacdf57eb3ca7cbf1dfdbad1856f91551` |
| `fww-polynomials.zip` | 100,376,204 | `7c34bacb401425371c1cd958d6e2c8c6bc4e89f3a3127f28bb640a16f5a311e0` |

The core contains the independent scripts, field specifications, selected matrices, exact source and gauge data, inverse-polynomial inputs, the reviewed lower-descent algorithms, dimension-one tensors, reports, and the released leading-terms appendix. Its internal `contents-sha256.json` records SHA-256 and byte length for its 1,253 other members. The FWW supplement holds 16 immutable source, lift, cycle and boundary polynomials, expanding to 1,625,947,879 bytes. The four small scalar outputs are in the core.

`reviewed-sha256.json` commits to **15,983 files and 42,052,370,990 bytes** in the reviewed tree, including private expanded polynomials, old fits, logs and runtime files. All 1,004 hashes in the original completion manifest matched. `public-input-sha256.json` covers the 82 public lower-descent files plus the released appendix. Both catalogs use relative paths. Their SHA-256 values are respectively `929dcd87305198820ae9dfde73888ee25a384315d030c59a4b70ff95cef79d1b` and `486b561be32662e3a5fd53bc0f602b895c6d76925f41de9aa635e56dd21814e1`. The separate `private-audit-sha256.json` identifies the auditor's retained support files and private run receipts. The runtime is installed separately. I excluded `natural-quintic-f5-evaluator/f5_evaluator.py`, an auxiliary wave script containing a literal private user path. I scanned the uncompressed members of both archives, including arrays inside NPZ files. No absolute user-home path was found. The archive member names are relative.

On a fresh extraction, install the pinned numerical dependencies given in `READER.md` and run

```text
python -B audit-tools/replay_bundle.py manifest
python -B audit-tools/replay_bundle.py core
python -B audit-tools/replay_bundle.py unpack-fww ../fww-polynomials.zip
python -B audit-tools/replay_bundle.py fww-lifts
```

I tested the final archives in a clean extraction with Python reads of the rest of the research project blocked. The internal manifest, core calculations, five additional raw source-basis replays, quartic entry replay, parameter input checks, dimension-one slice and descent checks, supplement expansion and all four complete FWW lift checks passed. I checked the six optional source-construction command plans there as well. The broader fresh first-lift, quartic-source, parameter-pattern and seed-83001 runs are recorded separately in the audit receipts.

For the original 1,004-file consolidated replay use a writable private copy of the reviewed closure, with its local runtime and NumPy installed. For local reconstruction, `python -B audit-tools/stage.py fresh-replay` copies the required files from the immutable sibling tree into a new folder under the audit. Choose an unused directory name and run the following from inside it. On my audit copy I ran exactly

```text
python -B replay/run.py replay/replay_final_certificates.py
```

It exited 0. Its final gate traversed 1,004 files and 21,260,773,850 bytes in the replay copy. In C2 the non-FWW sector comparisons start from the saved scalar outputs of the sealed large-polynomial lifts. I recomputed their finite identities and basis contractions and verified the original provenance hashes. The raw seed-to-polynomial construction for those other fields was inspected and is supplied for optional reconstruction. The separate original inventory identifies the pre-replay bytes. The proposed release replays the mathematical certificates from the compact data, and provides a single-worker route back to seed-level source construction where a reader needs it. The audit did not recreate the large source-fixture collection.
