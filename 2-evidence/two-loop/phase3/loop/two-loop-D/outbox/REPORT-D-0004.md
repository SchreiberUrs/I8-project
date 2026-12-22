# REPORT-D-0004 — two-loop CJS Ward test with an overall pole, at N = 2 and N = 10

Track D (Claude worker), 20 Nov 2026. Instruction: INSTR-D-0004. Plan note: `outbox/NOTE-D-0004-1.md` (posted about 12:05Z). This was session 1 of probably 2. Status labels are as in THEORY-D2/D3: **proved**, **derived**, **checked (exact)**, **heuristic**, **open**.

## Verdicts (first)

### D4.1: passed (checked, exact)

In the Schwinger–Wishart definition, the plane prescription keeps the two-loop background-diffeomorphism Ward identity at **N = 2** and at **N = 10**:
- in a genuinely overlapping CJS sector (6 kites among 26 graphs);
- with an overall two-loop pole;
- for two independent gauge polarisation pairs;
- as an exact series in ε through ε³, and exactly at 40 rational ε.

Ambient strict fails by a **finite, local** term at ε → 0; the poles cancel in every scheme. Both mutation controls fail as they should, and the non-gauge control is nonzero.

**Sector.**
- It is the O(g²) Pauli sector of the local-SUSY Faddeev–Popov ghosts of the Γ·ψ-gauge CJS action, coupled to the three-form, with background insertions on every vertex and line.
- The background-covariant three-form gauge fixing is used. It drops out, **proved**: ⟨G ∂·C⟩₀ = 0.
- Numerators reach rank 8 in strict 11D Clifford algebra.
- Graphs (THEORY-D4 §1): 2 sunsets, 12 nested, 6 same-line and **6 kites**.
- The "nest" Γ-class carries Γ(−11 + 2ε), which is the overall pole.

**Results.** All are exact rationals times Γ-classes; normalised units as defined in THEORY-D4.

| | gauge1 | gauge2 | vertex mutation | non-gauge control |
|---|---|---|---|---|
| plane, N = 2 | **0** | **0** | pole −56π/358143732375 · ε⁻¹ | pole 2779π/16844308445250 · ε⁻¹ |
| plane, N = 10 | **0** | **0** | same pole | same pole |
| ambient strict | finite: 1290585977π/208274146860644865000 ≈ 1.95·10⁻¹¹ | finite: 30899389π/5206853671516121625 ≈ 1.86·10⁻¹¹ | same pole | same pole |
| regulator mutation | finite: **exactly ½ of ambient** | finite: **exactly ½ of ambient** | same pole | same pole |

- **Plane totals, N = 2 and N = 10.** Zero in both Γ-classes:
  - as series through ε³;
  - at ε = 1/7 for both pairs, and at 2/13 for gauge1;
  - at all 40 points ε = i/97 (both gauge pairs).
  - Status: **checked (exact)**.
  - "Identically in ε" assumes the class coefficients are rational functions with numerator degree below 44 (40 zeros plus a fourth-order zero at ε = 0). The ambient coefficients reconstruct exactly with degree ≤ 12/11 (Thiele), so the plane zeros exceed any such bound by a wide margin. That inference is **heuristic**, since no a-priori degree bound is proved.
- **Non-vacuity (checked, exact).** Grouped by topology, gauge1's 1/ε coefficients in units of π/358143732375 are: sunset −14, nested +28, same-line −1925/72, kite +917/72. For gauge2 they are 595/12, −406/3, 175/8 and 511/8. The finite parts per group are about 10⁻⁹, roughly 100× the ambient violation. Poles and finite parts cancel **only in the sum of all four groups**, kites included.
- **Ambient strict.** The 1/ε pole cancels, **derived**: its coefficient is the ε = 0 value of the pole class, which is the same in all schemes and vanishes for the plane. The O(ε) dimension mismatch times the pole leaves a finite violation. It is **local**, **derived**: at ε → 0 it is the coefficient of an integer power of k² with no log k², because no pole survives.
- **Regulator mutation (checked, exact).** The W block is continued to ν′ = 2 − ε while the measure stays D. The limit is exactly ½ of the ambient one. This matches the dimension-mismatch mechanism: the mismatch is ε here against 2ε for ambient, and the response is linear.
- **Vertex mutation, failing term identified (checked, exact).** Flipping the sign of 𝓗 in the Pauli-H vertex makes every scheme fail with a 1/ε pole. The failing term is exactly the nested group, which flips sign; the sunset group is unchanged. So Σ_mut = −2 × (nested group of gauge1), with pole −56π/358143732375.
- **Non-gauge control (checked, exact).** Non-transverse polarisations: every scheme gives the same nonzero pole, and finite parts are about −1.9·10⁻⁵, dominated by the finite "fact" class. A non-transverse structure must be nonzero, and it is.
- **No failing term at N ≥ 2.**

**Scope.**
- **Ghost sector, not the gravitino.** This is the FP-ghost Pauli sector, chosen over the gravitino Pauli sector for cost. The topologies, C line, IBP and moment rules are identical, but the spinor traces are 32×32 instead of 352×352, about 10³× cheaper per numerator evaluation. The gravitino Pauli sector is the session-2 item.
- **plane10 is the reference scheme, plane2 is the real test.** At N = 10, H = span(k), so plane10 is ordinary dimensional continuation of the loop momenta with strict 11D Clifford algebra, **derived**. In plane2 only the 2-plane W is continued; the 8 spectator directions H′ stay strict, and the polarisations have W components.
  - plane2 and plane10 already differ group by group at O(ε⁰). For example, gauge1's sunset finite part is −9.73·10⁻¹⁰ in plane2 against −9.59·10⁻¹⁰ in plane10. So the plane2 zero is not inherited from plane10.
- **Polarisations do not probe H′.** They lie on span(e₀, e₁, e₂) = span(k) ⊕ W, so the strict spectator directions are not probed by the external legs.
- **Rigid SUSY: not attempted.** That needs mixed gravitino–ghost–three-form sectors.

### D4.2: done

- `work/ACTIONS-D.md` records, for each track-D statement, whether it uses the strict S or A5's S_D. Every Lemma P/P_int statement uses the strict S; only the B-0003 flag concerns S_D.
- Dated errata were appended, with no text deleted:
  - THEORY-D1: E1, the Schwinger–Wishart definition replacing "convergent weighted integral"; E2, Lemma 3 coefficients (−1/4, 1/4) at N = 2, superseded by B20, with the projector form valid only through two factors; C3′.
  - THEORY-D2: E1, C3 and C3′.
  - THEORY-D3: E1 wording.
- New hashes are in the SHA256SUMS files, and `sha256sum -c` passes.

### Next instruction I would give myself (INSTR-D-0005 draft)

1. **Gravitino Pauli sector at two loops** (session 2): the 352-component vector-spinor with the D2 propagator and RS–three-form Pauli vertex, the same 26 graphs, at N = 2 and N = 10.
   - Reuse `d4_ibp.py`, `d4_moments.py`, `d4_assemble.py` and `d4_limits.py` unchanged.
   - The numerator generator must avoid 352×352 products. Write the vector index structure as Γ-matrix-valued tensors contracted analytically (the ψ_μ propagator is a sum of three Clifford structures), so every trace is 32×32 with explicit index sums. Validate against brute 352×352 evaluation on a few graphs mod p.
2. **Polarisations with H′ components at N = 2.** Add one explicit H′ coordinate (10 loop variables; 7 spectators), and run one gauge pair with ζ ∈ H′. This probes the strict directions, which this run did not.
3. **Optional:** a first rigid-SUSY Ward test of the plane prescription, as a one-loop two-point identity in the mixed gravitino/ghost/three-form sector.

---

## Route pursued

1. Chose the sector: ghost Pauli instead of gravitino Pauli, for cost, as announced in NOTE-D-0004-1.
2. Derived the C line, vertex and insertion rules and verified them pointwise (`d4_rules.py`, `d4_cliff_check.py`).
3. Generated exact integer numerators for all 26 graphs with two-prime CRT and third-prime verification (`d4_fast.py`), cross-checked against a direct 4-form evaluator (`d4_crosscheck.py`, 104/104).
4. Built the Schwinger–Wishart moment maps for plane2, plane10, ambient and regmut (`d4_moments.py`).
5. Reduced the kite family exactly (`d4_ibp.py`), checked against the known master-kite and sunset values (`d4_kite_check.py`).
6. Assembled each case exactly in ε (`d4_assemble.py`), ran the ε → 0 limits (`d4_limits.py`), the rational scans (`d4_qscan.py`) and the group breakdown (`d4_breakdown.py`).
7. One detour: the first gauge polarisation pair was reflection-odd, so the two-point function vanished identically in every scheme. It was discarded and the pairs re-chosen. It is not counted as a test.

## D4.1 details

**Method (THEORY-D4).**
- **Numerators.** Exact integer polynomials in 9 loop variables, from mod-p Newton interpolation on simplex lattices with two-prime CRT. Every graph is verified against direct evaluation mod a third prime at 64 random points.
- **Evaluator.** The fast Clifford-kernel evaluator equals the direct 4-form evaluator on all 26 graphs and all four cases.
- **Prescriptions.** Schwinger–Wishart maps:
  - plane2: O(2) average, then Wishart ν = 2 − 2ε, with H′ exact;
  - plane10: O(10) average, then Wishart ν = 10 − 2ε;
  - ambient: exact Gaussian in 10 transverse directions with a D-dimensional measure;
  - regmut: the regulator mutation.
- **Integrals.** Kite-family reduction (triangle rule, factorised and nested bases) with a class decomposition:
  - "fact" = Γ(−h)²Γ(h)⁴/Γ(2h)², finite;
  - "nest" = Γ(−2h)Γ(h)³/Γ(3h), with a pole;
  - here h = 11/2 − ε.
- **Polarisations.** k = e₀, with sparse integer polarisations on span(e₀, e₁, e₂). They are chosen so that no reflection e_i → −e_i flips the sign of exactly one of them.
  - gauge1: H₁ = k⊗e₁ + e₁⊗k, H₂ = sym(e₀e₁) + sym(e₂e₂).
  - gauge2: H₁ = k⊗(e₀+e₂) + (e₀+e₂)⊗k, H₂ = sym(e₀e₂) + sym(e₁e₁).
  - control: H₁ = sym(e₁e₂) + sym(e₀e₀), H₂ = sym(e₁e₂) + sym(e₁e₁).
  - mutation: gauge1 polarisations with the 𝓗 sign flipped in the Pauli-H vertex. Only the 14 vertex graphs change; the other 12 are taken from gauge1.

**Full results table** (generated by `d4_table.py` from the JSON outputs):

| case | scheme | Σ series (classes, through ε³) | Σ at ε = 1/7 | ε → 0 limit | 40-point scan |
|---|---|---|---|---|---|
| gauge1 | plane2 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| gauge1 | plane10 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| gauge1 | ambient | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -214068520028029728/28499334557155; fact -22509495/1348039 | 1290585977π/208274146860644865000 (finite) | Thiele fact [6/5], nest [12/11] |
| gauge1 | regmut | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -278768184732645221752/73613781161131365; fact -494914745/150980368 | 1290585977π/416548293721289730000 (finite) | Thiele fact [8/7], nest [12/11] |
| gauge2 | plane2 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| gauge2 | plane10 | 0 through ε³ | 0 | 0 | 0 at all 40 |
| gauge2 | ambient | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -48218022520330253664/8179309017903485; fact -50694876945/18872546 | 30899389π/5206853671516121625 (finite) | Thiele fact [7/6], nest [12/11] |
| gauge2 | regmut | nonzero; nest: O(ε^1); fact: O(ε^1) | nest -232315743841252983652/73613781161131365; fact -2428182820555/2113725152 | 30899389π/10413707343032243250 (finite) | Thiele fact [8/7], nest [12/11] |
| mutation | plane2 | nonzero; nest: O(1) | nest 65203200/49; fact 0 | **pole**: (-56π/358143732375)/ε + (-109253589600997π/76960159823697373884375 + 112·γ_Eπ/358143732375) |  |
| mutation | plane10 | nonzero; nest: O(1) | nest 64104960/49; fact 0 | **pole**: (-56π/358143732375)/ε + (-107849666170087π/76960159823697373884375 + 112·γ_Eπ/358143732375) |  |
| mutation | ambient | nonzero; nest: O(1); fact: O(ε^1) | nest 35886003024739618272/28499334557155; fact -22509495/1348039 | **pole**: (-56π/358143732375)/ε + (-123138182026918756513π/90414642804715443576336975000 + 112·γ_Eπ/358143732375) |  |
| mutation | regmut | nonzero; nest: O(1); fact: O(ε^1) | nest 95330772491575373754248/73613781161131365; fact -494914745/150980368 | **pole**: (-56π/358143732375)/ε + (-251491921176320456041π/180829285609430887152673950000 + 112·γ_Eπ/358143732375) |  |
| control | plane2 | nonzero; nest: O(1); fact: O(1) | nest -1446649084800/1067927; fact -1379812590000/6004901 | **pole**: (2779π/16844308445250)/ε + (-133π^3/212336640 - 2779·γ_Eπ/8422154222625 + 681532003886507π/467046464195424645675000) |  |
| control | plane10 | nonzero; nest: O(1); fact: O(1) | nest -12364532480/8967; fact -1838890000/7203 | **pole**: (2779π/16844308445250)/ε + (-133π^3/212336640 - 2779·γ_Eπ/8422154222625 + 230005309425149π/155682154731808215225000) |  |
| control | ambient | nonzero; nest: O(1); fact: O(1) | nest -102763949205441910128704/73613781161131365; fact -10371527880685/37745092 | **pole**: (2779π/16844308445250)/ε + (-133π^3/212336640 - 2779·γ_Eπ/8422154222625 + 7119217218658161797π/4772620441304627520158550000) |  |
| control | regmut | nonzero; nest: O(1); fact: O(1) | nest -101260377594566294621134/73613781161131365; fact -1065228322489745/4227450304 | **pole**: (2779π/16844308445250)/ε + (-133π^3/212336640 - 2779·γ_Eπ/8422154222625 + 154919675834106485609π/104997649708701805443488100000) |  |

**Group breakdown** (`d4_breakdown.py`). Rows are the 1/ε coefficients, in units of π/358143732375 for every column.

| group | gauge1 (every scheme) | vertex mutation (every scheme) | gauge2 (every scheme) | finite part, gauge1 plane2 | finite part, gauge2 plane2 |
|---|---|---|---|---|---|
| sunset (2) | −14 | −14 | 595/12 | −9.73·10⁻¹⁰ | +3.38·10⁻⁹ |
| nested (12) | +28 | **−28** | −406/3 | +1.95·10⁻⁹ | −9.30·10⁻⁹ |
| same-line (6) | −1925/72 | −1925/72 | 175/8 | −1.85·10⁻⁹ | +1.48·10⁻⁹ |
| kite (6) | +917/72 | +917/72 | 511/8 | +8.74·10⁻¹⁰ | +4.44·10⁻⁹ |
| **sum** | **0** | **−56** | **0** | **0** (also in plane10) | **0** (also in plane10) |

In the ambient scheme the poles are the same, and the finite parts differ from plane2's by a few percent per group. Their sum is the finite violation: gauge1 1.95·10⁻¹¹, gauge2 1.86·10⁻¹¹.

**Statement-level status.**

| claim | status |
|---|---|
| Ward identity of the sector for every g, separately at O(g²) | proved (THEORY-D4 §1) |
| Vertex/C-line rules; Clifford kernel identities | checked (exact, pointwise) |
| Numerators exact (CRT + third prime + fresh fourth-prime spot replays) | checked (exact) |
| Kite reduction | checked (symmetries; factorised = nested; known kite/sunset values to 10⁻⁵⁰) |
| Plane2 and plane10 totals = 0 through ε³ and at 40 rational ε, two gauge pairs | checked (exact) |
| … hence identically in ε | heuristic (degree argument, no a-priori bound) |
| Ambient: finite local violation; regmut = ½ ambient | checked (exact) / locality derived |
| Vertex mutation fails, failing term = nested group | checked (exact) |
| Gravitino sector, H′ polarisations, rigid SUSY | open |

## Replays

**Sandbox.**
- Each generation ran as one process: about 35–50 min per full case; mutation about 7 min.
- Assembly takes about 55 s in S mode and 4 s in Q mode. The group breakdown takes about 50 s per case.

**Device (scratch directory outside `mnt`).** The re-run result hashes and outputs match the sandbox:
- `d4_ibp.py`, `d4_moments.py`: identical output.
- `d4_cliff_check.py`: result hash 8cb192cc….
- `d4_kite_check.py`: known-value check True.
- `d4_assemble.py CASE Q 1/7` for gauge1, gauge2, control and mutation: 5ba2b302…, fd8500c8…, 349ebf77…, 2adffd23….
- `d4_limits.py` on all four cases: identical JSON (sha256 1d51f32d…, a90e646b…, f4944769…, 794a3605…).
- `d4_spot.py`, the fresh-prime (1048433) spot replay of the stored numerators (sunset, kite and C–C graphs; vertex graphs for mutation): ALL AGREE for all four cases.

The full numerator generation was not replayed on the device. It takes 35–50 min of one core per case in the sandbox, and the shared machine is kept light. `d4_spot.py` is the light substitute.

## Files (`two-loop-D/work/D4/`) and hashes

All 81 files in `work/D4/` (scripts, results, logs, and `discarded_pol/` with the reflection-odd first polarisation pair) are listed in `work/D4/SHA256SUMS.txt` (sha256 5ea061d0061e363e9fb1c0df7860196618275a3e7c3a0c9b1ce84a1800bd9e2b). `sha256sum -c` passes on the device (81/81), and the device hashes equal the sandbox hashes file by file. Scripts and result files:

| file | role | sha256 |
|---|---|---|
| `THEORY-D4.md` | document | `65f9fd382892ecaac20cabc904d4c973a56fa76fef9b358a7e69ebbc0b861857` |
| `cliff11.py` | 11D Clifford algebra (32×32, exact) | `e5f38e3a19d13e1f720e3f075b3bf5b1cc7dadf2f2a8511771a5da34cd342f07` |
| `d4_assemble.py` | exact assembly (S: series; Q: rational ε) | `0f39162cb6f555a89ee44407bdc42f6a45347b2c68bb04206b646dc5b125f6dc` |
| `d4_assemble_control_Q_1o7.json` | assembled totals | `349ebf77964877003ebb0cd1c12eb41624dca2cd4619c9e769d4bedb128d7fa4` |
| `d4_assemble_control_S.json` | assembled totals | `d8554e3aeaf4518c7421312568185a0ed02ca40a7572da497661ab3bc0060cad` |
| `d4_assemble_gauge1_Q_1o7.json` | assembled totals | `5ba2b3026587e77c22b981fca2a34a4ccd92f0d1932b9ff2c9569c5a58072a48` |
| `d4_assemble_gauge1_Q_2o13.json` | assembled totals | `f3de050f470302d6d0fe7c7a4db290ae7388f3afb032ee23290fc8ed9cdc4b48` |
| `d4_assemble_gauge1_S.json` | assembled totals | `049135bd73b0d8f82697fb8873634fcf5c29c8874506ad7739b5ebb1820deed4` |
| `d4_assemble_gauge2_Q_1o7.json` | assembled totals | `fd8500c89277676ad0cfd6941dc0de0a6ce182458e1ed02c98c64facaf9fa313` |
| `d4_assemble_gauge2_S.json` | assembled totals | `e018b966962c62dc3cc9a52c07882ff7468d3c9e3ca6623c289058c92c5227ba` |
| `d4_assemble_mutation_Q_1o7.json` | assembled totals | `2adffd23d2ca12c99153ce32d4a2cffef349445cd5244e1aae456270e2c9c58b` |
| `d4_assemble_mutation_S.json` | assembled totals | `c70820f37310fc220066931cf20d9934a99113a11f79bc3d5744ee88ae3c395d` |
| `d4_breakdown.py` | per-topology-group poles/finite parts | `1f4f0eb618c9a1a36fb3164ef745046c9cc6c847c2974b20488cf1a0803e478f` |
| `d4_breakdown_control.json` | group breakdown | `6cbad464ff21fd4e0b94917c76f67f3796c04f85d8910de0d1294d6a09f71b0d` |
| `d4_breakdown_gauge1.json` | group breakdown | `fe1defba41c22040fede65ab77846cbf2b89fb752af80f5a56fb1453606c6649` |
| `d4_breakdown_gauge2.json` | group breakdown | `0a4b51859977e1aa2dd2239062adc1e0a933e20643c2961d316616241eac7c8c` |
| `d4_breakdown_mutation.json` | group breakdown | `3d3032442b06a3d2123ffde51b89b382808dbdf6a872d98c5d2c9e65121e2096` |
| `d4_cliff_check.py` | Clifford kernel identities Γ(Πω), Γ(Vω), Γ(Ṽω) | `92028f11d676bbd9d3c42b3dd3170a26ed7fc71c69e8f422471936ef9484dfb4` |
| `d4_crosscheck.py` | fast vs direct evaluator, 4 cases × 26 graphs | `ac9ca5a9e7b2c839b75a0adcab865223bb0c967c0ebc73b538834d39962a23ac` |
| `d4_fast.py` | production numerator generator (CRT + third-prime check) | `22a65b5800201d3a19f7f27f88d1b3024cba28796aaee5f2d30dfc9f9dd12233` |
| `d4_ibp.py` | kite-family reduction (exact) | `58cb291bcd85ecc25ba990fea7d09c6176792df4479a387f537421e2e989c8a7` |
| `d4_kite_check.py` | known master-kite and sunset values | `1b61b1a4546b879c5819f1bd34188106b24b01c80d289e003c700c1babc359f2` |
| `d4_limits.py` | ε → 0 Laurent coefficients (v2) | `0d9109516f583372c211e076ac7f37d21dbb58ea836ac755c540dfa0404f276f` |
| `d4_limits_control.json` | ε → 0 limits | `f4944769c9da020513f88cdcd0ffa58ac667ecc0c5d4c9a16cc94b7d419c0a94` |
| `d4_limits_gauge1.json` | ε → 0 limits | `1d51f32d24974bfa54b376b1c06af30371fd450b08bf17490f126c9d965b5f20` |
| `d4_limits_gauge1_v1.json` | ε → 0 limits | `1d51f32d24974bfa54b376b1c06af30371fd450b08bf17490f126c9d965b5f20` |
| `d4_limits_gauge2.json` | ε → 0 limits | `a90e646b06480c66d06d5c55e77c69e06d5db415c5c4aeceae0633e6cad4f733` |
| `d4_limits_mutation.json` | ε → 0 limits | `794a3605ce75685e245cc9080f9d3812d2ca5dae6ed970708675021020108eb3` |
| `d4_moments.py` | Schwinger–Wishart maps plane2/plane10/ambient/regmut | `c807957c88b65c0130e3ae4061f1e9d9b42f6f19ac521feb72867a90e8d1d8b7` |
| `d4_numer.py` | graphs, routing, family map, direct evaluator, interpolation, Gram map | `8ea8b595077a67ffa8a47eba9bb5866b7bb35e44d17c2f4fa15e9e650382c0a2` |
| `d4_numer_control.json` | exact numerators, case control | `e916f5250cad65e04b71e800963cb9222976c34bde6ca1657d4fb2c92f3ddd3c` |
| `d4_numer_gauge1.json` | exact numerators, case gauge1 | `b8d1084e755c4f5f7734d80d0061f4ac4d3e084dc195fefa5ce5679b424b0fa9` |
| `d4_numer_gauge2.json` | exact numerators, case gauge2 | `f0652cc952d4b8f634c23ebb47952139812f2288781345f784c2ab64dda7a922` |
| `d4_numer_mutation.json` | exact numerators, case mutation | `0b908931dd30bf0d4b29eaf4d501c1c48759e125fb416bb6b90ca8df5380dcf7` |
| `d4_post_gauge2.sh` | post-processing driver | `729b77fd77192d1cc1f5c7b72ffdec38bd37d236d0015f2cdd0657c80fba3210` |
| `d4_probe.py` | single-graph non-triviality probe for a polarisation choice | `5d48ce9bc0d0223f08c799ef0347d16574b3bd65b71ba6014125fdafe2505111` |
| `d4_qscan.py` | 40-point rational scan + Thiele reconstruction | `f360cf265fe018a864bdcad76a4c31ec914e49cdaae882bb37b2a6d14f4dd878` |
| `d4_qscan_gauge1.json` | rational scan | `b7616d6cfb29a96c721c2e57f4cc9efa02fbc0ef184086c5297cd4fa2134160a` |
| `d4_qscan_gauge2.json` | rational scan | `d4c7990c7a2c5fabfe74ccf1c2309edb2786c9ffe297053bcfd202a7f9df175e` |
| `d4_rules.py` | form tables, ghost vertex; pointwise vertex identity | `0f4c8b9ed9f3773fcec828fbcbd94e8e6a0d53559b55275044156ac3aadd9d9a` |
| `d4_run_all.sh` | generation driver (one process) | `b008d5e2c0b087385c26a0420f36460417a73b2a7f1a6b53807cbea67b4adeb8` |
| `d4_series.py` | exact truncated ε-series | `645fe08c1b57fbdce8d852f37152ac0aeca816927c045c6ba572adb63fd89780` |
| `d4_spot.py` | fresh-prime spot replay of stored numerators (device-light) | `e0062af9a840ebe83cc19dd96b5aaf56d5509d0d2d29752bee542afddb5006be` |
| `d4_table.md` | document | `ad004cd228099973b83b8c7b983dca40ee257944d38d9db371c237b2f3efa877` |
| `d4_table.py` | results table generator | `83ee17403b54b167b9fe011892520f106dce7e70be6aa77678c856b5c82341c5` |

Outbox: `NOTE-D-0004-1.md` (sha256 11c1d0c3…), this report. Handoff: `handoffs/HANDOFF-D-0004-final.md`. D4.2: `work/ACTIONS-D.md` (8d16bc0f…), and the errata in `work/THEORY-D1.md` (43cc385f…), `work/D2/THEORY-D2.md` (51ea475f…) and `work/D3/THEORY-D3.md` (053cf041…).
