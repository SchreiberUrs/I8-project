# Verification of the S3 characteristic-zero reconstruction

**[proved] Verdict — proof correct.** Five distinct primes in the package range, each above 60,000,000, suffice to reconstruct all 262 rational rows of **each orientation covered at those five primes**. I independently recovered the denominator, both numerator bounds, and the strict CRT inequality from the frozen inputs. The sufficient prime count is unchanged.

**[conditional] Funding scope.** After two complete compatible orientation-2 collections, three additional such collections suffice for the orientation-2 read. The two-orientation equation also needs sufficient orientation-1 residues or a separately proved orientation relation. The proof gives a count of collections. It supplies no 90 CPU-hour runtime bound.

[checked] The report under review is `work/char0/outbox/REPORT-char0.md`, SHA-256 `e8e292b445fab76fd4bc03ccca039c2411b2c6192b45afd5210c0bdbba905b16`. The digest matches `COMMIT-char0.txt`. All 18 entries of the v1.1 manifest matched the files, and the manifest digest matched `VERSION.txt`. Package filenames below refer to `work/strategy/agent-B/stages/package-v1.1/`. Report line numbers refer to that sealed char0 report.

## 1. Object being bounded, signs and degree

[checked] **Report lines 13–15.** `i8theta.py:36–51` constructs ten integer momenta and both sets of integer polarizations. The eight neutral momenta are common to all 262 rows. Leg 8 carries the vector in orientation 1, leg 9 in orientation 2. There are four charged coordinates per row. `i8theta.py:86–107,262–273` sums their contributions with the Wick permutation sign, the signed integer Jacobian and the chart sign (−1)^(L₂−1), where L₂ is the middle listed length. The chart signs in order 166, 256, 346, 355, 445 are −,+,−,+,−. The five external shape weights are all + by `work/twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md:5`. `readout.py:54–71` then gives A=(X₂−X₁)/8 and A₂=X₂/4. No graph symmetry divisor is added to the value of a canonical placement.

[proved] For j hubs of kind J, the pattern conditions at `i8theta.py:70–84` force one charged Sp/Sm site, 4+j interior B sites and 5−j interior J sites. Interior B has degree zero in the offsets. Interior J and Sp/Sm each have degree at most one. Each BF hub contributes at most one and each J hub at most two. Thus the total is bounded by (5−j)+1+(2−j)+2j=8. `theta_kernel.c:78–118,121–142,150–174` implements these factors by integer sums and products. This also bounds every offset exponent by eight, so four-bit exponent packing and base-nine moment indexing cannot carry into a neighboring coordinate.

## 2. Denominators and Jacobians

[proved] **Report lines 17–21, 33–35.** For a path of m=L−1 labelled sites, write Qᵣ for its successive prefix momenta. At `i8theta.py:162–190` the increasing total-degree update multiplies the old generating series by (1−Qᵣ·t)⁻¹. The −1 index used for an absent coordinate selects the extra untouched zero array entry. A monomial with multi-index κ receives the spacing-simplex multiplier ∏κᵢ!/(m+|κ|)!. This follows by expanding (ΣsᵣQᵣ)^κ and using the ordinary simplex integral ∫s^β=∏βᵣ!/(m+|β|)!. There is no reciprocal simplex-volume factor. The constant moment is 1/m!, including m=0.

[proved] `theta_kernel.c:180–203` splits each degree-n factor among three paths with the integer multinomial n!/(a₀!a₁!a₂!). It assigns each occurrence both one path exponent and one power of xₐ or xₐ−1. Thus both moment tables have the **same total degree** h≤8. The final contraction at lines 205–208 is a sum of products. The modular products fit in signed 64 bits for p<2²⁶. The sum at lines 190–195 has at most 45 already reduced summands per recursive call, and the contraction reduces after each multiply-add. Dropping an intermediate term that is zero modulo p preserves the exact integral’s residue. Since Σmₐ=10, ∏(mₐ+kₐ)! divides (10+h)!, which divides 18!.

[proved] At `i8theta.py:192–214`, the Gamma ratio is ∏(1/2)ₜₐ/(3/2)₍Σₜ₎ = ∏(2tₐ−1)!!/(2Σtₐ+1)!!, with (−1)!!=1. The fixed exponent eₐ=5−mₐ is nonnegative and sums to 5. Expanding the difference powers gives Σtₐ≤13. All angular denominators divide 27!! before the explicit factor 1/4 in line 212. Consequently 4·18!·27!! clears the raw rows; the further factor eight clears the signed read.

[proved] For the sharper bound, fix the shape and h. Let F clear all path factorial products and T clear the angular moments including 1/4. Independently of the signed-difference recursion, xₐ−1=−Σᵦ≠ₐxᵦ on the simplex. Every mixed angular moment is therefore an integer combination of the pure degree-h increments of e. The pure moments themselves occur when d=0, so their denominator LCM is exactly T. Every product is in (FT)⁻¹ℤ. Multiplication by a Jacobian divisible by g leaves denominator dividing FT/gcd(FT,g). Taking the LCM across h and shapes needs no assumption about cancellation in the final row.

[checked] **Report line 23 and table.** I expanded each 10×10 Jacobian along its first five columns into complementary 5×5 momentum minors and enumerated every labelled set partition. This check uses no modular determinant and no Bareiss elimination. Every nonzero absolute determinant is 243. Reordering a path permutes rows. Exchanging two equal-length paths preserves absolute determinant as well. The three two-dimensional routing vectors sum to zero, and permuting them induces a linear map of determinant ±1 on their span. The distinct labels make reversal and the allowed path swap act freely for these shapes. Thus the counting divisor is two or four. It accounts for the presentation orbit exactly once at `i8theta.py:110–160`. No package prime divides 243.

| [checked] Shape | Nonzero set partitions | Canonical placements | Maximum patterns per vector slot | Positive mass | Shape denominator |
|---|---:|---:|---:|---:|---:|
| 166 | 32 | 115,200 | 4 | 1/633600 | 15,559,084,148,402,995,200,000 |
| 256 | 160 | 230,400 | 4 | 1/1140480 | 5,186,361,382,800,998,400,000 |
| 346 | 320 | 230,400 | 4 | 1/1330560 | 5,186,361,382,800,998,400,000 |
| 355 | 640 | 184,320 | 4 | 1/3193344 | 398,950,875,600,076,800,000 |
| 445 | 960 | 207,360 | 4 | 1/3991680 | 199,475,437,800,038,400,000 |

[checked] The LCM is **D_X=15,559,084,148,402,995,200,000**. Its prime divisors are 2,3,5,7,11,13,17,19,23. The default checker’s two p₁ moment spots passed; my independent homogeneous expansion also matched all 15,015 admissible entries of the five frozen x-tables at 67,108,819. All 162 polarized path-moment checks passed across lengths zero to five and orders zero to eight. Evidence and full per-shape counts are in `../independent-char0-bounds.json`.

## 3. Absolute size of the numerator

[proved] **Report lines 39–57.** The C recursion substitutes yₐ=(xₐ−1)Q̄ₐ+xₐΣᵦ≠ₐQ̄ᵦ, with Q̄ a convex average of prefixes including zero. Therefore Q+yₐ is the convex combination, with weights 1−xₐ and xₐ, of Q−Q̄ₐ and Q+Σᵦ≠ₐQ̄ᵦ. Differences of two prefixes on the same path are signed contiguous-subset sums. Prefixes from distinct paths are disjoint, and their sums are subset sums. The same reasoning covers zero and the full prefix at the two hubs, and a momentum sign does not change the norm. Direct enumeration of all 1,024 subsets gave K²=34.

[proved] At `theta_kernel.c:83–102`, B is the skew matrix of the simple bivector h∧a, of operator norm ‖h∧a‖. The J matrix is, up to sign, the skew matrix of the Hodge dual of h∧a∧k. It is simple in dimension five and has norm at most K‖h∧a‖. The sum over the epsilon permutations supplies each alternating component with unit coefficient. Sp/Sm has matrix ±(kvᵀ−(v·k)I) or its transpose. Its operator norm is at most 2K‖v‖. At lines 121–142 the BF tensor has squared Frobenius norm 2(5−1)‖k‖². The J tensor has squared norm 3!‖k₁∧k₂‖². Lines 162–170 contract the two hubs with the tensor product of the three chain matrices. Cauchy–Schwarz bounds the constant by 2(√8)^(2−j)(√6)^j≤16. The eight internal momentum factors give K⁸. This proves the reported integrand bound with the nine form areas and one vector norm.

[checked] I recomputed each squared area from its ten squared 2×2 minors. The maximum neutral product is 441365760. The four ceiling square roots sum to 424317 and 247012 for the two orientations. The positive mass is E[xᵉ]/(4∏mₐ!), and the sum of mass × placements × 243 × maximum patterns is 648. The triangle inequality gives |Xₒ|≤16·34⁴·648·Cₒ entrywise. The resulting bounds on the **cleared integer numerators** are

| [checked] Integer | Upper bound on absolute value |
|---|---:|
| D_X X₁ | 91,471,356,191,601,693,609,471,889,322,803,200,000 |
| D_X X₂ | 53,249,157,199,923,447,662,626,928,276,275,200,000 |
| 8D_X A | 144,720,513,391,525,141,272,098,817,599,078,400,000 |

## 4. CRT, readout and coverage

[proved] **Report lines 65–94.** Reduce D_X Xₒ mod p at each distinct prime carrying orientation o. Two candidate integers of absolute value ≤Bₒ differ by at most 2Bₒ. If their residues agree, the prime product divides that difference. A product strictly greater than 2Bₒ gives a unique centered representative. The conservative signed bound gives the following exact comparison.

```text
60,000,000^5 = 777,600,000,000,000,000,000,000,000,000,000,000,000
      2 B_A = 289,441,026,783,050,282,544,197,635,198,156,800,000
```

[proved] Five primes in the stated range therefore suffice. Four package primes cannot meet this particular bound, since their product is below 2¹⁰⁴. This is a sufficient bound for the frozen computation; sharper heights could reduce the count. Six distinct primes anywhere in the package range also suffice. The centered reconstruction uses the 262 raw rows for each orientation and applies a fixed rational detector afterwards. A prime-dependent elimination basis or a list of scalar readouts does not supply those rows.

[checked] `make_detector.py:21–44` constructs M=[B | G·upper] and P=G·c exactly before reduction. Its −1/(8·den) is part of the classical lift solution. It does not enter D_X. The code checks rational rank and denominator invertibility and prints the comparison with the released P. The frozen rank certificates `work/strategy/agent-B/checks/fixture_exact_flint.out:3–8` and `fixture_detector.out:2–9` record rank B=220, rank M=230 and the lift identity. I independently checked all 17,598 entries of ℓB over ℤ. The copied projection script checked rank 32, annihilation of M and readings on P at each of the three archived input primes. This audit relies on the existing exact certificate for C=ℓG·upper and rank M; it did not rerun the full characteristic-zero lift solve.

[proved] If uC=0, the primitive row n proportional to uℓ kills M. With vᵢ=nᵢ(10P) and aᵢ=nᵢ(8D_X A), |aᵢ|≤B_A‖nᵢ‖₁. The nonzero pivot v₂₂ leaves 31 independent rows proportional to v₂₂nᵢ−vᵢn₂₂. Their vanishing is equivalent to the required proportionality. The coefficient is 10a₂₂/(8D_X v₂₂). [checked] The bounds replay gave denominator LCM 10 for the released P and max |10Pᵣ|=4,101,904. The fixed-basis replay gave the stated 2399/2342-bit coefficient limits and all 31 residual bounds, with maximum 2406 bits. These large heights do not enter the five-prime raw-row inequality.

[checked] **A certificate-consumption qualification.** `work/char0/check_projection.py:156–174` prints the even-orientation test separately. On five synthetic collections with X₁=0 and X₂=8(9/512)P, it correctly printed the even test as false and returned success for the signed coefficient. Four near-floor primes were rejected. A controller certifying both assertions must check both outputs. This affects the interpretation of an exit status and does not require an additional prime. See `../independent-char0-consumer.json`.

[checked] The v1.0 fixture and C kernel agree byte-for-byte with v1.1. In the Python placement sum the sole change is skipping an orientation when it was not requested. The frozen p₁ result has both orientations. [conditional] Five orientation-2 collections settle A₂. They settle the full signed projection through A₂ only if the even projection N(X₁+X₂)=0 is separately established over ℚ. With p₁ covering both and p₂ covering only orientation 2, one full-coverage plan uses three new both-orientation collections plus orientation 1 at p₂. Each input collection still needs verified manifests and complete work-unit coverage.

[reported] `work/s3-run/results/collect.txt:1` records 6,720/6,720 p₁ units and 625.9 summed worker-hours for both orientations. `i8theta.py:323–342` sums per-unit elapsed times. `work/strategy/agent-B/stages/CHAR0-PLAN.md:49–55` gives 27–31 notebook wall hours for orientation 2 with multiple workers. [forecast] The 90 further CPU-hours in the sealed report assumes 30 CPU-hours per compatible collection. That rate is not established by the cited timings.

## 5. Classical side claim and scope

[checked] **Report lines 96–112.** `work/strategy/agent-B/stages/s0b_third_order_rows.py:33–55` uses both charged orientations and the stated two sewings. `cochains.py:165–179` chooses qₚ≠0, uses eᵢ/qₚ in the form slot and qₚeᵢ−qᵢeₚ in the vector slot, in the stated order. [proved] For a gauge-independent open form t, q·t=0, so the sum gives g(t). The pivot denominator cancels. For the reverse sewing, adding a multiple of q to an extension of the open covector has zero pairing with the form tensor. The split count is 262·8·(126+84)=440,160 seven-leg evaluations as an upper bound. The one-prime classical inequality also checks, since 2,143,381,725+4,101,904=2,147,483,629 and the first bound is strict. [conditional] The exact sewing route still requires rationally identified cochains. The alternative one-prime argument still requires the proposed integrality and height of 10S.

[checked] I ran unchanged, hash-verified copies of both char0 checkers serially at niceness 19 on one core. The bounds replay used 3.710 child CPU-seconds and the projection replay 4.304. The independent arithmetic witness used 1.528 CPU-seconds on its recorded run. Transcripts, scripts and detailed results are in `work/audit-parent/`; the running record is `NOTES-char0.md`. The known p₁ outcome was used only for the saved-result cross-check and the separate preregistration arithmetic. At 67,108,859 and 67,108,837 the target 9/512 gives residues 40,501,245 and 22,413,303. The two-prime height threshold 47,453,121 is conditional on a much stronger height assumption. The denominator, absolute bound, and independent CRT inequality use no measured loop residues. No S3 production unit or new prime run was launched.

[open] The bound establishes how complete residues can decide the rational target. This verification did not recover the physical coefficient, prove the 31 conditions on an assembled rational S3 result, or certify the unmeasured cost of future runs.
