# REPORT-D-0005: gravitino Pauli sector at two loops ([P₁P₁] piece), and strict spectator directions at N = 2

Track D (Claude worker), 20 Nov 2026. Instruction: INSTR-D-0005, session 2 of the overall-pole test. Plan note: `outbox/NOTE-D-0005-1.md` (posted 15:46Z). Status labels are as in THEORY-D2/D3/D4: **proved**, **derived**, **checked (exact)**, **heuristic**, **open**.

## Verdicts (first)

### D5.1: partial. The [P₁P₁] piece of the CJS gravitino Pauli sector passed (checked, exact); [P₁P₂] and [P₂P₂] are open

**Decomposition (exact identity, proved covariance).**
- The CJS gravitino–three-form coupling equals 12ψ̄_μ(Γ^μYΓ^ν − Γ^νYΓ^μ)ψ_ν, with Y = Γ(ω) (checked exactly).
- Each piece, P₁ = (Γ·ψ)‾Y(Γ·ψ) and P₂ = ψ̄_μΓ^νYΓ^μψ_ν, is separately background-covariant. So the O(g²) two-point function a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ has three **separately transverse** pieces; CJS is a = b = 12.

**[P₁P₁] result.** In the genuinely overlapping two-loop sector (26 graphs including 6 kites; overall pole Γ(−11+2ε)), with full 352-component gravitino lines (D2 propagator S9 and the full RS–graviton vertex) and the new Pauli-H vertex, the plane prescription keeps the Ward identity:
- at **N = 2** and at **N = 10**;
- as an exact series through ε³, exactly at ε = 1/7, and at all 40 points ε = i/97;
- for two independent gauge pairs, gauge1 and gauge2 (the 40-point scan was run on both).

**Controls and comparisons.**
- Ambient strict fails by a finite, local term: 1796910334π/301253676709147036875.
- The regulator mutation fails by exactly ½ of that.
- The vertex mutation fails with a pole in every scheme, located in the vertex-insertion groups.
- The non-gauge control is nonzero in every scheme, with a pole.
- The group poles cancel only in the full sum, kites included.

**Validation.** The fast evaluator equals a direct 352-dimensional evaluator mod p on 26/26 + 14/14 graphs.

**[P₁P₂] and [P₂P₂]: open.**
- The [P₁P₂] evaluator is built and equals the 352-dimensional brute force on 13 graphs. It costs about 1 CPU-hour per kite graph, so it was not generated.
- [P₂P₂] needs a Clifford-basis kernel (crossed four-index contraction).

**No failing term at N ≥ 2 in what was computed.**

### D5.2: passed (checked, exact)

Polarisations with components in the strict spectator directions do not break the N = 2 plane prescription. In the ghost-Pauli/three-form sector:
- the gauge vector lies purely in the strict direction e₃ ∈ H′, and the second polarisation has an e₃ component, with e₃ kept as an explicit loop coordinate;
- plane2 is **0** through ε³, at ε = 1/7, and at all 40 points ε = i/97. plane10 is 0 too;
- ambient and regmut fail by the same finite terms as D4's gauge1.

That last point is a built-in check. The pair is the O(10)-rotated D4 gauge1 pair, so O(10)-invariant schemes must agree with D4, and they do. In the plane2 scheme the cancellation is a different one: the group finite parts differ from D4.

**D5.3 (optional): not attempted.**

### Next instruction I would give myself (INSTR-D-0006 draft)

1. **Complete the CJS gravitino Pauli sector:** generate [P₁P₂] and [P₂P₂] for gauge1, the vertex mutation and the control, and assemble a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ at a = b = 12.
   - Prerequisite: a compiled Clifford-basis kernel (C via ctypes; gcc is present). Work in the basis {Γ^A}, |A| ≤ 5, where F₄ and the membership-restricted F-maps are diagonal and Γ^μ, p̸ act as (weighted) signed permutations. Index sums then cost about 10⁵ instead of 10⁹ flops per point.
   - Validate against `fast_p1p2` (already equal to brute on 13 graphs) and against `brute` for [P₂P₂].
   - Reuse the D4/D5 integration, moments, assembly, limits and breakdown unchanged.
2. **Optionally,** a second D5.2 pair mixing W and H′ (ζ = e₁ + e₃) or a D5.2 vertex mutation.
3. **D5.3 (rigid SUSY) only after item 1.**

---

## Route pursued

1. **Read the D2 gravitino rules and the CJS coupling** (15:35–15:50Z). The CJS Pauli combination turned out to equal 12(Γ^μYΓ^ν − Γ^νYΓ^μ) exactly. That splits the sector into three separately transverse pieces, [P₁P₁], [P₁P₂] and [P₂P₂] (THEORY-D5 §1). Plan note posted 15:46Z.
2. **D5.2 first, on the second core.** The ghost sector was extended to 11 loop variables (one explicit strict H′ coordinate) and checked exactly against D4 (moments: 1712 checks; numerators: two graphs). The gaugeH generation then ran in the background.
3. **D5.1, in four steps.**
   - Built a direct 352-dimensional evaluator (`brute`) for any Pauli weights (a, b) per vertex.
   - Built the fast [P₁P₁] evaluator: effective spin-½ lines, analytic RS-vertex contractions, and the D4 C-line kernel.
   - Validated it on all 26 + 14 graphs, mod p.
   - Generated gauge1, mutation and control.
4. **Detours.**
   - Two overflow bugs in the brute evaluator (float64 sums past 2⁵³) gave false mismatches at first. They were found and fixed before any comparison was accepted.
   - The first gauge1 generation was killed after 11 of 26 graphs, because coefficients reached 39 bits, the edge of the two-prime CRT range. It was restarted with adaptive three-prime CRT and per-graph checkpoints.
5. **[P₁P₂].** The fast evaluator was written and validated (13 graphs), then timed. At about 1 CPU-hour per kite graph, generation was deferred.
6. **[P₂P₂].** Reduction analysed; not built (THEORY-D5 §3).

## D5.1 details

**Sector and decomposition (THEORY-D5 §1).**
- The CJS coupling is ψ̄_μ(Γ^{μνρσλτ}ω + 12Γ^{ρσ}ω^{μν}{}_{ρσ})ψ_ν = 12ψ̄_μ(Γ^μYΓ^ν − Γ^νYΓ^μ)ψ_ν. **Checked, exact** (`d5_pauli_check.py`).
- With independent couplings a P₁ − b P₂, the O(g²) two-point function a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ has each coefficient separately transverse. **Proved:** each of P₁ and P₂ is covariant on its own.
- This session generated **Σ₁₁ = [P₁P₁]**, with the full 352-component gravitino lines inside:
  - the D2 propagator S9 at ξ = −9/4;
  - the D2 RS–graviton vertex with all its pieces (determinant, curved-gamma, spin-connection and gauge-fixing);
  - the Pauli-H vertex (THEORY-D5 §1).

**Evaluator.**
- tr₃₅₂[P₁ 𝒮_B P₁ 𝒮_A] = tr₃₂[Y Ŝ_B Y′ Ŝ_A], with Ŝ = 𝒥̃_α 𝒮 𝒥_β, α, β ∈ {Γ, HΓ}.
- The effective lines are computed by analytic contractions:
  - 𝒥̃S9 = −4q and S9𝒥 = −4q;
  - (𝒥̃_H S9)_s = AΓ_s + 9(HΓ)_s q̸ − 2trH q_s;
  - V block tensors are contracted by GEMM;
  - both forms were checked exactly against dense 352×352 products.
- The C line uses the D4 Clifford kernel.

**Validation (checked, exact, mod p).** The fast evaluator equals the direct 352-dimensional evaluator (`brute`: Pauli vertex built as 352×352 per 3-form index of the C line, full 352×352 line products) on **26/26 gauge1 graphs and 14/14 mutation vertex graphs** (`d5_validate*.log`). The relation is fast = 2^{1+n_C} brute, because the direct evaluator uses Π unscaled.

**Exactness.**
- Newton interpolation on simplex lattices mod two primes, then CRT, then verification against fresh evaluations mod a third prime at 64 random points per graph.
- Coefficients reached 39 bits, the edge of the two-prime range. The generator therefore adds a third CRT prime whenever verification fails, and then verifies mod a fourth prime. Which primes each graph used is recorded in the JSON.

**Integrals and prescriptions.** As in D4 (`d4_ibp.py`, `d4_moments.py`, assembly, limits and breakdown; renamed copies only change file names). The schemes are plane2 (N = 2), plane10 (N = 10), ambient strict, and the regulator mutation (ν′ = 2 − ε). Polarisations are those of D4 (gauge1, gauge2, control).

**Results.**

| piece, case | plane, N = 2 | plane, N = 10 | ambient strict | regulator mutation |
|---|---|---|---|---|
| [P₁P₁] gauge1 | **0** | **0** | finite: 1796910334π/301253676709147036875 ≈ 1.87·10⁻¹¹ | finite: **exactly ½ of ambient** |
| [P₁P₁] gauge2 | **0** | **0** | finite: 15649432π/32442703645600450125 ≈ 1.5·10⁻¹² | finite: **exactly ½ of ambient** |
| [P₁P₁] vertex mutation | pole −896π/29009642322375 · ε⁻¹ | same pole | same pole | same pole |
| [P₁P₁] non-gauge control | pole 14120312π/55257753854642625 · ε⁻¹ | same pole | same pole | same pole |

- **Plane, gauge1.** Zero in both Γ-classes:
  - as series through ε³;
  - exactly at ε = 1/7;
  - at all 40 points ε = i/97.
  - Status: **checked (exact)**.
  - The ambient and regmut class coefficients reconstruct as rational functions of degree ≤ 12/11. "Identically in ε" is therefore **heuristic**, as in D4.
- **plane10 = 0 is also an end-to-end check of the new rules** (Pauli-H vertex, effective lines, scales). plane10 is ordinary momentum continuation, under which the Ward identity must hold if the rules are right.
- **Non-vacuity (checked, exact).** Group 1/ε coefficients, gauge1, in units of π/87028926967125:
  - sunset +12684;
  - nested −25368;
  - same-line +16030;
  - kite −3346.

  The poles cancel only in the sum of all four groups, kites included. The finite parts per group are about 10⁻⁹ against an ambient violation of about 2·10⁻¹¹.

  gauge2 behaves the same way: group poles (units π/783260342704125) sunset 89460, nested −241652, same-line 208530, kite −56338, cancelling only in the sum.
- **Ambient strict.**
  - The pole cancels and a finite violation remains: 1796910334π/301253676709147036875.
  - It is local, **derived** as in D4: the limit has no log k².
  - The regulator mutation gives exactly ½ of it (898455167π/301253676709147036875). That matches the dimension-mismatch mechanism (ε against 2ε), as in D4.
- **Vertex mutation, failing terms identified (checked, exact).** Flipping 𝓗 → −𝓗 in the Pauli-H 4-form part gives a 1/ε pole in every scheme, −896π/29009642322375. It sits entirely in the groups that carry a vertex insertion:
  - sunset 4228 → 2996 and nested −8456 → −8120, in units of π/29009642322375;
  - same-line and kite are unchanged.
- **Non-gauge control (checked, exact).** With non-transverse polarisations every scheme has the same nonzero pole, 14120312π/55257753854642625 ≈ 8.0·10⁻¹⁰, and finite parts of about −1.5·10⁻⁶ (dominated by the finite "fact" class). A non-transverse structure must be nonzero, and it is.

Full table (`d5_table.py`):

| case | scheme | Σ series (classes, through ε³) | Σ at ε = 1/7 | ε → 0 limit | 40-point scan |
|---|---|---|---|---|---|
| p1p1_gauge1 | plane2 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| p1p1_gauge1 | plane10 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| p1p1_gauge1 | ambient | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -1757985059363288832512/220841343483394095; fact 13703440/4044117 | 1796910334π/301253676709147036875 (finite) | Thiele fact [6/5], nest [12/11] |
| p1p1_gauge1 | regmut | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -22921697404671149197952/5962716274051640565; fact 520685555/764338113 | 898455167π/301253676709147036875 (finite) | Thiele fact [8/7], nest [12/11] |
| p1p1_gauge2 | plane2 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| p1p1_gauge2 | plane10 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| p1p1_gauge2 | ambient | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -98876689202895021568/73613781161131365; fact -29251491880/9436273 | 15649432π/32442703645600450125 (finite) | Thiele fact [7/6], nest [12/11] |
| p1p1_gauge2 | regmut | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -2693061717890944912448/5962716274051640565; fact -2283127660985/1528676226 | 7824716π/32442703645600450125 (finite) | Thiele fact [8/7], nest [12/11] |
| p1p1_mutation | plane2 | nonzero; nest: O(1) | nest 115916800/441; fact 0 | **pole**: (-896π/29009642322375)/ε + (-1748057433615952π/6233772945719487284634375 + 1792·γ_Eπ/29009642322375) |  |
| p1p1_mutation | plane10 | nonzero; nest: O(1) | nest 341893120/1323; fact 0 | **pole**: (-896π/29009642322375)/ε + (-1725594658721392π/6233772945719487284634375 + 1792·γ_Eπ/29009642322375) |  |
| p1p1_mutation | ambient | nonzero; nest: O(1); fact: O(ε^1) | nest 52840936568783203071488/220841343483394095; fact 13703440/4044117 | **pole**: (-896π/29009642322375)/ε + (-34233835079448554798π/130778322628249123744344553125 + 1792·γ_Eπ/29009642322375) |  |
| p1p1_mutation | regmut | nonzero; nest: O(1); fact: O(ε^1) | nest 1497651718538111440498048/5962716274051640565; fact 520685555/764338113 | **pole**: (-896π/29009642322375)/ε + (-293001371815196743π/1080812583704538212763178125 + 1792·γ_Eπ/29009642322375) |  |
| p1p1_control | plane2 | nonzero; nest: O(1); fact: O(1) | nest -20885844352870400/9486395541; fact -8827912160000/486396981 | **pole**: (14120312π/55257753854642625)/ε + (-4207π^3/87071293440 - 28240624·γ_Eπ/55257753854642625 + 6277945025308384018π/2681255370137908462739465625) |  |
| p1p1_control | plane10 | nonzero; nest: O(1); fact: O(1) | nest -121675521167360/56431161; fact -308895712000/15752961 | **pole**: (14120312π/55257753854642625)/ε + (-4207π^3/87071293440 - 28240624·γ_Eπ/55257753854642625 + 2059862607744270526π/893751790045969487579821875) |  |
| p1p1_control | ambient | nonzero; nest: O(1); fact: O(1) | nest -13621907139769702781152256/5962716274051640565; fact -48242878086380/2293014339 | **pole**: (14120312π/55257753854642625)/ε + (-4207π^3/87071293440 - 28240624·γ_Eπ/55257753854642625 + 51788193703283835679267π/21527799366837267047335169503125) |  |
| p1p1_control | regmut | nonzero; nest: O(1); fact: O(1) | nest -13373734764855771830453728/5962716274051640565; fact -1260947361970195/64204401492 | **pole**: (14120312π/55257753854642625)/ε + (-4207π^3/87071293440 - 28240624·γ_Eπ/55257753854642625 + 102193814311484850959789π/43055598733674534094670339006250) |  |

**[P₁P₂] (open; evaluator validated).**
- `fast_p1p2` (THEORY-D5 §3) equals the brute-force value on 13 graphs: A|B, C|C, x|y, x|A, A|x, y|B, B|y, C|x, A|C, C|B, A|A, B|B and x|C.
- Generation was not attempted. Its index sums cost about 5·10⁸ flops per point for the six kites (121 kernel calls for A|B and B|A; 11 × the C-line term pairs for the C-carrying kites), which is about 1 CPU-hour per kite graph.

**[P₂P₂] (open).** Reduction analysed; it needs the Clifford-basis kernel (THEORY-D5 §3).

## D5.2 details

**Setup (THEORY-D5 §4).**
- Ghost-Pauli/three-form sector of D4.
- One explicit strict H′ coordinate y = e₃, so 11 loop variables (u, x, y, plus O(7) spectator Grams).
- plane2: W block Wishart in ν = 2 − 2ε, y exact Gaussian, spectators Wishart₇.
- Polarisations gaugeH: H₁ = k⊗e₃ + e₃⊗k (gauge vector purely in H′), H₂ = sym(e₀e₃) + sym(e₁e₁).

**Checks (checked, exact).**
- The moment maps agree with D4's on every monomial expressible in both variable sets (1712 checks).
- The 11-variable generator reproduces D4's gauge1 numerators for x|y and x|A.
- A one-graph probe gives a nonzero ambient value.

**Results.**

| scheme | Σ (gaugeH) | ε → 0 |
|---|---|---|
| plane, N = 2 | **0** through ε³ and at ε = 1/7; 0 at all 40 points ε = i/97 | 0 |
| plane, N = 10 | **0** | 0 |
| ambient strict | nonzero, O(ε) in both classes | finite: 1290585977π/208274146860644865000 |
| regulator mutation | nonzero, O(ε) | finite: exactly ½ of ambient |

- **The strict directions pass (checked, exact).**
  - The external gauge vector lies entirely in the strict spectator direction e₃ ∈ H′. The other polarisation also has an e₃ component.
  - The plane prescription at N = 2 keeps the two-loop Ward identity identically in the checked sense.
- **A built-in consistency check (checked, exact).**
  - gaugeH is the O(10) rotation (e₁ → e₃, e₂ → e₁) of D4's gauge1 pair. The O(10)-invariant schemes must therefore reproduce D4 exactly, and they do: ambient and plane10 totals and every group value are identical to REPORT-D-0004's gauge1.
  - This independently tests the 11-variable pipeline.
- **The plane2 cancellation is new (checked, exact).** In plane2 and regmut, which are not O(10)-invariant, the results differ from D4:
  - the plane2 group finite parts change, e.g. sunset −9.553·10⁻¹⁰ against −9.732·10⁻¹⁰ in D4;
  - the regmut series differs from O(ε²) on.

  So the plane2 zero for gaugeH is a separate cancellation, not the rotated D4 one.
- **Poles.** The group poles are the same as D4's (all schemes coincide at ε = 0). They cancel only in the full sum.

## Replays

**Sandbox.**
- [P₁P₁]: 53–66 min per full case (single-thread BLAS, one process per core); the mutation about 18 min.
- D5.2 (11 variables): about 2 h.
- Assembly takes about 75 s in S mode and 6 s in Q mode.

**Device (scratch directory outside `mnt`; each call under 45 s).** The re-run results equal the sandbox's:
- `d5_pauli_check.py`: result hash c8640d63….
- `d5g_moments.py`: identical output, including the 1712 D4-consistency checks.
- `d5_assemble.py p1p1_gauge1 Q 1/7`: result hash 7e5fe15c…; `d5_limits.py p1p1_gauge1`: identical JSON (dcab30d5…).
- `d5g_assemble.py gaugeH Q 1/7`: result hash 689c8916…; `d5g_limits.py gaugeH`: identical JSON (1d51f32d…, the same file content as D4 gauge1's limits).
- `d5_spot.py gauge1` (x|y, A|B, C|C) and `d5g_spot.py gaugeH` (x|y, A|B, C|C): fresh-prime spot replays of the stored numerators, ALL AGREE.
- `d5_assemble.py p1p1_mutation|p1p1_control Q 1/7`: result hashes eb9ef304… and 6bc4b314…; limits JSON identical (38c716ea…, 950d41d3…).
- `d5_spot.py control` (x|y, C|C) and `d5_spot.py mutation` (x|y, C|y): ALL AGREE.
- `d5_assemble.py p1p1_gauge2 Q 1/7`: result hash 63ec8e1e…; `d5_limits.py p1p1_gauge2`: identical JSON (f947211a…).

The full numerator generations and the 352-dimensional brute validations were not re-run on the device. They take minutes to hours and need more than 45 s per call; background jobs do not survive a device call.

## Files and hashes

All 105 files in `work/D5/` are listed in `work/D5/SHA256SUMS.txt` (sha256 001b43717b9b3fb84e231a4ff71bfbba100338533590b1852064b1c321656675). They comprise:
- `f/`: D5.1, the gravitino sector;
- `g/`: D5.2;
- the reused D4 modules, copied unchanged;
- logs and run drivers.

`sha256sum -c` passes on the device (105/105), and the device hashes equal the sandbox hashes file by file. Scripts and results (logs, drivers and the unchanged D4 copies are omitted here):

| file | role | sha256 |
|---|---|---|
| `THEORY-D5.md` | theory note | `7d452aa30918d532c9684fae15415e0588ff96bf75024e17906c540adaae9edb` |
| `f/d5_assemble.py` | assembly (d4_assemble with d5 file names) | `dafee93a84b57059e84d4b0fc4a0b5cd686d35f35b6b253ca79557e60b5316fd` |
| `f/d5_assemble_p1p1_control_Q_1o7.json` | assembled totals | `6bc4b31426f0644335372fce6dc2475535a5f62d9640841aec5e42662eba5683` |
| `f/d5_assemble_p1p1_control_S.json` | assembled totals | `682e95c5703aa924913071bf7c2b22dee62c282a5ce381f22059b4f93d63f776` |
| `f/d5_assemble_p1p1_gauge1_Q_1o7.json` | assembled totals | `7e5fe15c0fcf2fafafa46a644c9bf08a503fc21ed13c3d8e58bb607d9aebba49` |
| `f/d5_assemble_p1p1_gauge1_S.json` | assembled totals | `523f05191771e20a3001d27cdbe17cca41fc5f00bdca37549db4c47dea2ee503` |
| `f/d5_assemble_p1p1_gauge2_Q_1o7.json` | assembled totals | `63ec8e1e0bd6a6ff5039630ccd048c6eff445b3e6f644cd10c65746b6c107d96` |
| `f/d5_assemble_p1p1_gauge2_S.json` | assembled totals | `02577c27357bde5c031b271881bf49cb3c838987837622e6dbc1efdeb879acec` |
| `f/d5_assemble_p1p1_mutation_Q_1o7.json` | assembled totals | `eb9ef3046b66d10c23d02b32ebed3aa528492aa42ea6caf417c7d84be66349cc` |
| `f/d5_assemble_p1p1_mutation_S.json` | assembled totals | `2595fefe670abde1c5e0590f3ae1d62aa7140c1604fc3f56801b000b6bdafa75` |
| `f/d5_breakdown.py` | group breakdown | `1695d36dc7146a11f60d13c5a241f23cf69901a20af71f39f874b5f883dfeb16` |
| `f/d5_breakdown_p1p1_control.json` | group breakdown | `25653e7b9cf59f7fed701f8350a92d015a9723450ea21fdb47739cd511162ba0` |
| `f/d5_breakdown_p1p1_gauge1.json` | group breakdown | `0c2204b488d855357bf5d76b08ed7d87b4b2f086d1ce5de6611243cc4d6bf409` |
| `f/d5_breakdown_p1p1_gauge2.json` | group breakdown | `1ad431dd4021666b6822b59f9f92e06a87c5ec284709e9c39eab360599ba1301` |
| `f/d5_breakdown_p1p1_mutation.json` | group breakdown | `06bd2ce15d73e53c6cd2b15e40ccf08eaf82be6d83517549ba68adefdab248b7` |
| `f/d5_core.py` | gravitino sector: brute 352-dim evaluator; fast [P1P1]; fast [P1P2] | `10545554b9f621e7d094fda1430c8b8ec3954e9e8a183a7d0f95533feb8f51ba` |
| `f/d5_gen.py` | numerator generator (adaptive CRT, checkpoints) | `b59d0a7a656bda33527be98657d7343846b1dd362e4396bdec28aa285aad4851` |
| `f/d5_limits.py` | eps -> 0 limits | `9cc9e771716d0779eee24d37fdf1a80b984d4cf009132f85e27384b0636a630a` |
| `f/d5_limits_p1p1_control.json` | limits | `950d41d3521b3f97e2c2c1f154945718b4f51d3201e1c709462e61f1ace63bf6` |
| `f/d5_limits_p1p1_gauge1.json` | limits | `dcab30d5b8fab98909a32e9535485a828b2af03ef7ae7365c21a9a75ca02d7a4` |
| `f/d5_limits_p1p1_gauge2.json` | limits | `f947211a4a533e571ca4bae985b2793bb4cfeb4399c5b915fe697fa3ea608f11` |
| `f/d5_limits_p1p1_mutation.json` | limits | `38c716eac8213c558eaa235fee185540119b317a892610269713c0f40512fcd8` |
| `f/d5_numer_p1p1_control.json` | exact numerators | `d869631d2cd72387b3392946156aa70eafb1dc6830fa33dff689558277d3d552` |
| `f/d5_numer_p1p1_gauge1.json` | exact numerators | `4fc6c603f9e711db2750b61d1e05d9e4ae20e5510584aaf98e42275e0c71d627` |
| `f/d5_numer_p1p1_gauge2.json` | exact numerators | `76f39d41a76870b82ac887edf313693951ddbb0dc4f26a099aad7f52225995a0` |
| `f/d5_numer_p1p1_mutation.json` | exact numerators | `3f78ff68dad390eab7b0a42604086743475aa17413b8b3bf409b36c90b7b5c87` |
| `f/d5_pauli_check.py` | CJS Pauli identity; line identities (exact) | `af1253053d262337098f01453272b657ab5b7ca3b0bfd016fa53ecdcac3aff63` |
| `f/d5_qscan.py` | 40-point scan | `6a068e723efe2689b36a329b2698f34234003e53ac4ce218b9532b9846cbf765` |
| `f/d5_qscan_p1p1_gauge1.json` | rational scan | `778eff07b36a3e74599abfc0336619085b5ec974508ea2e95d52e645d61be2e1` |
| `f/d5_qscan_p1p1_gauge2.json` | rational scan | `40805d956e2ef39e72358205a8689aa6f26544f757793b1d67ad24eae8dabc73` |
| `f/d5_rs.py` | D2 RS propagator S9 and RS-graviton vertex (verbatim copy) | `d4bcafaf9a6f932b7e8d5dd2ce45a4e474f2a2a015e97831b38f1848a48202ac` |
| `f/d5_spot.py` | fresh-prime numerator replay (device-sized) | `a12cd81cabd0cc8c548150e7cb7ecc19d7c9010ba0abf36c0b5887bf0a72f534` |
| `f/d5_table.md` | table | `199ad2a6d96c28283188a76d21b612ea490a7649875ee0c977a16706403ea4b7` |
| `f/d5_table.py` | results table | `6ffc494ce636ea446a65b34a6d6798c5507d3585731147d9f874c34d31515075` |
| `f/d5_validate.py` | fast [P1P1] vs brute, all graphs | `745ad93f6d7c089c8096439579cecc20d818915a26a43f10e96fa0626f2d34d1` |
| `f/d5_validate_p1p2.py` | fast [P1P2] vs brute | `5ddf1e70ba490fa8e3e409da4884b41a5af43f5a712bb2f866dea97e87ffee32` |
| `g/d5_table.py` | results table | `6ffc494ce636ea446a65b34a6d6798c5507d3585731147d9f874c34d31515075` |
| `g/d5g_assemble.py` | D5.2 assembly | `87cf5000ca6281a7488606b27572104de58af44f288a29633f2147f69a347e5c` |
| `g/d5g_assemble_gaugeH_Q_1o7.json` | assembled totals | `689c89162e65611aa3536f182c45ea8cde4ed9610cbc9a1bffd8e739d65a8abf` |
| `g/d5g_assemble_gaugeH_S.json` | assembled totals | `d615457cea86a16090ba9a98df8675f5ed89aaaaefc68093b4de0e9c8976edd6` |
| `g/d5g_breakdown.py` | D5.2 group breakdown | `7c058a77c8ef76423c50191508536d35016ad12e2f877bc82c7dea9f46167186` |
| `g/d5g_breakdown_gaugeH.json` | group breakdown | `7e012c83e7b1e67fd6ee8a3df0c92f2b34648f3a230229861e40640f0a3026ac` |
| `g/d5g_fast.py` | D5.2 numerator generator | `c1a7d36f462c3ce2d95fcf3ace42f6b880b141b97de7f080fbc319d052cd9499` |
| `g/d5g_limits.py` | D5.2 limits | `6e75148192db1d740cf20f97ffbbcb8ce78ffe162df363fa8675ac937eae78e7` |
| `g/d5g_limits_gaugeH.json` | limits | `1d51f32d24974bfa54b376b1c06af30371fd450b08bf17490f126c9d965b5f20` |
| `g/d5g_moments.py` | D5.2 moment maps + D4 consistency | `b6edd7f26e7ee8320b6597fc841bff543a1264842c68d54cd9df0ad90d5914f2` |
| `g/d5g_numer.py` | D5.2 library (11 variables) | `6b5e68a5d0195c5f79db38456c532712b632ae5219e81c1b32174269de932cd0` |
| `g/d5g_numer_gaugeH.json` | exact numerators | `9f4b0c1608a350c9781f91ba1378a9095040f6af3615b4b188a81d5e12947581` |
| `g/d5g_probe.py` | D5.2 consistency with D4 + probe | `f95475fc0177162a5a89a5273a268c79a79d33210404d4fd08d9ee88e9163973` |
| `g/d5g_qscan.py` | D5.2 40-point scan | `dec21fa52c7acc5214220add0134ae7a0eb2f4344b53d1518529e629ae0fe2b8` |
| `g/d5g_qscan_gaugeH.json` | rational scan | `4fccdbf248ebd53ce0289beb6465c6dec689413da4229fb2081af495508b9eae` |
| `g/d5g_spot.py` | D5.2 fresh-prime replay | `344f41f95585ddb502e7c7b83367f29e514c6fde67196af54b4c3f86759c07b2` |
| `g/d5g_table.md` | table | `1c815b427751511cbf1cd4287cf9dffd2d2e4c0c3cc18708edacd966c76d2d4b` |

**Other files.**
- Outbox: `NOTE-D-0005-1.md` (sha256 ab001e1c…) and this report.
- Handoff: `handoffs/HANDOFF-D-0005-final.md`.
- `work/ACTIONS-D.md` has a dated addition for D5.1 and D5.2 (now e52de302…). `work/SHA256SUMS.txt` is updated and passes `sha256sum -c` (19/19).
