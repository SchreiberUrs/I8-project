# REPORT — decisive check of NOTE-B-0005-9 (rank count 2234 > 2231)

Fresh agent, 19 Nov 2026, about 17:40–20:00Z. Writes only in `work/note9-check/`. Nothing in `loop/`, `I8/` or `archive/` was modified. No helper agents were used. No human expert has reviewed this. Labels: **verified** means recomputed here. **gap** means not settled. **error** means a claim shown false. All arithmetic is modulo p = 1009 unless stated otherwise. Every modular rank is a lower bound for the rank over Q, because all inputs are reductions of integral data. "Zero" results are exact identities modulo 1009 on the stated frames, not proofs over Q.

## Verdict

**(i) The inconsistency is real. Its cause is located, but which premise is wrong is not yet decided.**

- **Not a bookkeeping slip (verified).** Every rank in the sum replays from B's receipts. B's final joint receipt is 672, not the 662 quoted in NOTE 9. So the sum is rank R ≥ 789 + 672 = **1461**, and 1461 + 783 = **2244 > 2231**. The target 2231 also recomputes label by label.
- **The four new bridge columns are not needed (verified).** The NOTE 7 count already overflows: 1461 + 779 = 2240. The released set fits: 1461 + 761 = 2222.
- **Not a rescaling (verified).** A rescaling of rows against columns cannot raise rank R + rank C above dim T, because ranks do not change under a change of basis.
- **What the product test found.** I built the angular-two (T) part of genuine hook correction columns directly in the coordinates of B's rotation rows. Its construction passes four independent structural checks (§3).
  - The rows annihilate these columns in **output degree 6**, at **every GL3 weight with |w|₁ > 4**, and on the pure extremal flags.
  - The later-block rows at **output degree 10** do **not** annihilate them, at every small zero-charge GL3 weight (0,0,0), (1,0,−1), (2,−1,−1), (1,1,−2), (2,0,−2) and their GL3 images.
  - Those small-weight rows carry 357 of the 672 later-block pivots. They include 21 of the 25 new 422/440 pivots.
- **The mechanism (verified).** The hook columns are exactly invariant under the internal SO2 generator B = B_{e01+e23}. The degree-10 failure comes entirely from their angular-four/six parts, which lie in the labels 000, 110 and 220. Through B, these parts feed the angular-three output that the rows test.
  - Consequence: the rows are valid necessary conditions only on objects whose angular-four/six parts are removed by SO2-invariant contacts.
  - Lemma (§4): any such removal must change the large-label (321/330/422/411/440) angular-two coordinates of the hook columns.
  - The correction counts were made under the opposite premise: B NOTE 7 for 358/362, and the archive's 18:04/18:51 reduction behind the released 340. That premise is that higher-angular restoration acts only in the lower labels and leaves the large hook reads unchanged.
  - So **R and C are certified on different coordinates**, and C ⊄ ker R as counted. Every bound that subtracts both is invalid. The overflow is a symptom of this.
- **In the brief's terms.** The fault is a row–column mismatch, like (d), but not a normalization that rescaling could fix. It lives in the angular-four/six restoration. It concerns the old 647-block rows as much as the 15 (in fact 25) new ones. It concerns the hook columns of the released family as well as NOTE 7's.
- **What remains open.** The check does not decide which side is wrong, because two possibilities remain:
  - (A) Some genuine contacts are not B-invariant in B's fibre model. Then the rows are not valid necessary conditions in general.
  - (B) The archive's lower-label high corrections cannot SO2-compatibly remove the hook columns' angular-four/six parts. Then the higher-angular bookkeeping behind 403 + 761 has a gap.

**(ii) Consequence for 1472: stands as stated only conditionally. It is not refuted, but it is no longer clearly proved. No change of value is indicated.**

- 1472 = 2231 − 761 + 2 does not use the rotation rows. Under (A) it is untouched.
- Under (B), the label-wise high restoration (the 403 high corrections plus 761 leading corrections) and the claim that the hook columns' angular-four/six content lies in the 403-dimensional high target need re-examination.
- The arithmetic 1461 + 761 = 2222 ≤ 2231 gives no contradiction. The check gives no evidence that the value is wrong. It does give a concrete mechanism by which the premises behind it could fail. **Recommendation:** keep 1472 with an explicit "open risk (NOTE-9 mechanism, see `work/note9-check/`)" qualifier until computation P1 (§6) is done.

**(iii) Held bounds 756, 102, 33, 13: none can be restored.**

- All of them subtract rotation equations and correction ranks on the same 2231 coordinates. The two sets are certified on incompatible coordinates.
- 756 (NOTE 5) uses extremal rows only. For 321, 330 and 411 these are large-weight rows, which pass on the hook columns. For 000, 110, 220, 310 and 400 they are small-weight rows, which are untested or failing.
- A conditional reduced bound is possible only after P1: for example from the 210 large-weight later-block equations, which the hook columns pass. I do not claim one.

**(iv) Replay instructions and hashes:** §7.

## 1. Replays (verified)

| Quantity | Claimed | Replayed here | Script (copy in the cloud workspace, unmodified B code) |
|---|---:|---:|---|
| T = 184 + 941 + 1106 | 2231 | 2231 (per label below) | `scripts/n9_target_count.py` |
| rows 000 | 38 | 38 (19 × 2, minor 33) | `B5_fourspan_scalar.py` |
| rows 110 (value + jet) | 75 | 75 | `B5_fourspan_angular_jet_fixed.run` via `scripts/replay_prior.py 110` |
| rows 220 | 490 | 490 | `B5_fourspan_mixed_jet.run('220',12,0,6)` |
| rows 310 | 116 | 116 | `replay_prior.py 310` |
| rows 400 | 70 | 70 | `B5_fourspan_mixed.run((4,0,0),12,0,'verify')` |
| later block 321/330/411/422/440 | "≥ 662" (NOTE 9) | **672** = 445 + 103 + 99 + 17 + 8 | `B5_fourspan_cluster_five.py 15 0 1` (verify mode) |
| (B's independent 26-flag receipt) | — | 671 (read from receipt, not replayed) | `B5-4D-cluster-five-26.json` |
| hook 358 minor | det 252 | det 252 | `B5_raw_hook_replay.py` |
| hook + four bridges | 362 | 362 | `B5_raw_fourbridges.py 45 465 1` |
| quotient 418 + traces 3 | 418, 3 | not replayed (released certificates) | — |

T per label (`results/target_count.txt`), as copies × sections:

| Label | T |
|---|---:|
| 000 | 2 × 19 = 38 |
| 110 | 2 × 39 = 78 |
| 220 | 4 × 126 = 504 |
| 310 | 117 |
| 400 | 74 |
| 321 | 2 × 240 = 480 |
| 330 | 163 |
| 411 | 152 |
| 422 | 2 × 232 = 464 |
| 440 | 161 |
| **Total** | **2231** |

The middle degree counts only the even Fourier copies; the parity argument is an archive import. The prior labels (000, 110, 220, 310, 400) give 811 coordinates with rank ≥ 789. The later labels give 1420 with rank ≥ 672. Block-triangular bound: dim ker R ≤ 22 + 748 = 770.

Overflow table:

| Rows \ columns | 761 (released) | 779 (NOTE 7) | 783 (NOTE 8) |
|---|---:|---:|---:|
| 1436 (no 422/440) | 2197 | 2215 | 2219 |
| **1461** (final receipt) | 2222 | **2240** | **2244** |

So the overflow needs the 422/440 rows together with any hook-column count above 770. The four bridges are not needed.

Where the later-block rank sits (`scripts/n9_cluster_pivots.py`, leftmost-pivot attribution, so the counts are ranks of row prefixes):

| GL3 weights | Pivots | Of which 422/440 |
|---|---:|---:|
| \|w\|₁ > 4: (3,2,−1), (4,1,−1), (2,1,−3), (3,−1,−2), (3,0,−3), (1,−2,−3) | 210 | 0 |
| (2,1,1), (2,2,0), (3,1,0), (4,0,0) | 105 | 4 |
| small zero-charge (0,0,0), (1,0,−1), (2,−1,−1), (1,1,−2), (2,0,−2) | 357 | 21 |

## 2. Inputs and the archive

- The private-archive modules were taken from the workspace zip `I8-all-order-handoff-20261110.zip` (`research/work`, top level). This is the zip the G2 audit used.
- The controller's `archive/` copy appeared at 17:50. All 17 archive modules and data files I used are **hash-identical** to `archive/MANIFEST-sha256.txt` (§7).
- All 23 B-work inputs used are hash-identical to the originals in `loop/two-loop-B/work/`. The one exception is my path-patched copy of `B5_sixplane_11_sizes.py`, which changes only `ARCH`.
- Snapshots of what I staged: `scratch/archive-research-work.tgz` and `scratch/bwork-B5-snapshot.tgz` (hashes in §7).
- **Missing items:** none were needed for this check. Not available, and needed for P1: a serialized form of the archive's 403 high-correction contacts. The bridge-type families in particular (`seven_gram_polarized_bridges.py`, `seven_gram_double_cross.py`, `seven_gram_cross_bridges.py` and their JSONs) are present as code, but I did not build their fibre tensors.

## 3. The product test: construction and checks

**Coordinates of the rows (B's own).**

- T = ⊕_ν F_ν ⊗ S_ν. The fibre copies F_ν are `B5_fourspan_extreme.basis/fibre`: angular-two flavour-highest, Sp6-highest vectors in Λ(E ⊗ C⁴), at exterior degrees 4, 8 and 12 (even).
- A row is a combination of output exterior masks of degree < 12. It is applied to B_hi(T-element) (`E.higher`) at a GL3 weight, after annihilating all lower-label columns. This is `B5_fourspan_cluster.projections`.
- A T-element f ⊗ s is identified with its Λ(24)-valued value by lowering f and the label tensor with the same PBW words. This is B's `Mixed` convention.

**Columns.**

- I used the 204 pure chiral-hook columns of `B5-raw-six-211.json`, the independent-flag family of NOTE 7. Its type is that of the released hook columns.
- Each column is evaluated at B's **split conserved four-span frames** (`B5_fourspan_angular_jet_fixed.frames`, seeds 89801 and 89803). Label rows are J = Z[2..4] and J* = Z[9..11].
- The label tensor of each chiral factor is read on all (3,1)-slots, with augmented 7-row and 5-row minors and the column's Bose sum and masses. It is turned into chiral fibre coordinates with B's chiral module (`seven_gram_chiral_recoupling.chiral_basis('hook')`, lowered by Sp6 to its full 70-dimensional module, matching B's Weyl images at all 48 extremal weights).
- The six-plane product is formed with the archive's `theta_read`. The T-part is obtained by projection (contravariant same-key form) onto all lowered angular-two hw copies of all labels.

**Structural checks. All pass, and none was imposed.**

1. **Charge selection.** In the split frame the column's label tensor is nonzero only on zero-GL3-charge slots. This is predicted by column-parity counting and found on every column.
2. **Reflection symmetry.** Φ = reflect(Φ) at all exterior degrees 4–20 (3 columns), so the middle part is parity-even.
3. **Labels.** The T-part has components exactly in 000, 110, 220 (degrees 4, 8, 12, twice at 12), 310, 321, 330, 400 and 422. This is Sym²(211) ∩ T, as NOTE 7 states. There are no 411, 440 or odd-middle components.
4. **No other flavour types.** At the angular-two weights (3,3,1,1) and (4,4,2,2), and at the angular-four weights (4,4,0,0) and (5,5,1,1), Φ lies in the span of angular-2/4/6 isotypic vectors. These are hw copies plus their exact flavour descendants.

**Results** (`results/phi_hook_6_*_later_*.json`, `later_deg6.log`, `later_deg10.log`). Columns 0–3 were tested at frame 89801 and columns 0–2 at frame 89803.

- **B_hi of the T-part, output degree 6:** inside the span of B_hi(prior-label T copies) at every weight. So all rows are satisfied.
- **Output degree 10:** outside that span at the small zero-charge weights. There are 19 such weights (the GL3 images of (0,0,0), (1,0,−1), (2,−1,−1), (1,1,−2), (2,0,−2)). All 19 fail for 6 of the 7 cases; for 89801/col 0, 18 fail and (−1,2,−1) passes. So the later-block (cluster) rows are nonzero on the columns.
- **Weights with |w|₁ > 4,** including the pure extremes (3,0,−3) and (4,1,−1): B_hi(T-part) = 0. This is consistent with B's calibration (`B5_rotation_calibration/survey`), which tested only |w|₁ > 4.
- **Fibre-level scan of all 2485 symmetrized chiral-211 basis products.** Among extremal equal-charge pairs, B_hi kills all 42 with |w|₁ > 4 and none of the 33 with |w|₁ ≤ 4. B's calibration therefore could not have seen the small-weight behaviour.

## 4. Mechanism

**SO2 identity (verified).** Let

- X = [wedge Q₀₁ + ι Q₂₃] Φ, which equals `E.higher` on the angular-two weight spaces;
- Y = [wedge Q₂₃ + ι Q₀₁] Φ, taken on the angular-four weight spaces.

Then X + Y = 0 exactly at the angular-three output weights (k+3, k+3, k, k), k = 0, 1, 2, that is at output degrees 6, 10 and 14. The coefficient is λ = 1 in B's conventions. This holds for hook columns (frames 89801/col 0 and 89803/col 1), for 'symmetric' chiral columns (label-200 factors, 2 columns) and for 'alternating' chiral columns (label-110 factors, 2 columns). So the six-plane chiral products are invariant under the real SO2 generator B_{e01+e23}. The highest component of that generator is B's B_hi.

**Angular-four content (verified).** The hook columns have nonzero angular-four highest-weight parts in labels 000, 110 and 220 at degree 8, and an angular-six part in 000. The symmetric and alternating columns have T-labels only in {000, 110, 220, 400} (prior). The symmetric column has no non-angular flavour types at degrees 8 and 12 either.

**Lemma (within B's fibre model).** Let h be B-invariant, with no non-angular flavour types, and with angular-four/six part equal to −Φ's. Then for c' = Φ + h:

- Y(c') = 0, so X(c') = B_hi(c'_T) = 0;
- hence R_later(h_T) = −R_later(Φ_T) ≠ 0 in degree 10.

So **h must carry later-label angular-two content.** A lower-label-only SO2-invariant restorer cannot exist.

**Consistency checks of the lemma.**

- For a symmetric column (prior labels only), the same degree-10 test gives no failure. So the test has no false positives.
- Pointwise at frame 89801, 900 pure chiral symmetric/alternating/scalar columns span the top angular-four/six weights with saturated rank 82. The hook column is **not** in that span (rank 83). Each top weight separately is in the span. This is exactly what the lemma predicts.
- The archive's actual high corrections also use interchiral bridge contractions (archive 16:13/16:19). Those were not built here, so this pointwise test is **not** a statement about the archived 403.

**Why this produces the overflow.**

- The rotation rows test B_hi on angular-two coordinates. They are necessary only for objects that are B-invariant and free of angular-four/six parts.
- The correction ranks were counted on the large hook reads under the premise that higher restoration acts only in the lower labels. B NOTE 7 says "all 358 independent restrictions remain observable after higher restoration". The archive's 18:04 note says "restoring all higher-angular values preserves exactly this reduced read on the label".
- By the lemma, a correction restored in that way is not annihilated by the degree-10 small-weight rows. Adding rows (422/440) and columns (358 against 340) eventually pushes the incompatible sum over 2231.

## 5. Consequences

**N2, the bound 1472.**

- 1472 uses no rotation rows. It needs three things:
  - (a) the forbidden target is 2231 + 403 + 2;
  - (b) the 403 high corrections reach all leading angular-four/six coordinates;
  - (c) the 761 reads are functionals on that target that vanish on those corrections.
- Its high corrections are lower-label (Sp6 tensor products of 200, 110 and 000 chiral types). The hook columns' angular-four/six content lies in the labels and copies of the 403 target. Together with (b), there would then be a B-invariant lower-label restorer of the hook columns, which the Lemma forbids.
- Hence **at least one of these fails:**
  - (A) the archived high corrections, especially the bridge-type ones, are not B-invariant in B's fibre model. Then B's SO2 model, and with it the rotation rows, is not right for all genuine contacts, and 1472 is unaffected;
  - (B) (a) or (b) fails for the hook columns. Then 1472's proof has a gap; the size is unknown.
- Status: **conditional / open risk. Not refuted, no corrected value.**

**N3, the held bounds.** None can be restored, for the reasons in (iii) above.

**G2 audit statement** "every combination with only the released 761 is consistent". This is true as arithmetic (2222 ≤ 2231). But the mechanism found here concerns the released hook columns as well. Arithmetic consistency is therefore not evidence of safety.

## 6. What would decide it (next computations)

- **P1 (decisive for 1472).** Build the archive's 403 high-correction contacts in the same fibre model, including the bridge-type families (`seven_gram_cross_bridges`, `seven_gram_double_cross`, `seven_gram_polarized_bridges`). Test X + Y = 0 for them.
  - If some fail → case (A). The rows are not universally valid; 1472 stands.
  - If all pass → restore the hook columns pointwise with them. By the Lemma this cannot succeed, so (B) holds, and 1472's high-angular count must be redone.
  - Bridges need a fibre model for open-slot Lorentz contractions. The theta pairing used here covers only pure chiral products.
- **P2.** Prove the four-span charge selection and the SO2 identity over Q. They are numeric identities modulo 1009 here.
- **P3.** Exact rational replay of the later-block degree-10 failure on one column.

## 7. Replay and hashes

**Environment.** Python ≥ 3.10 and numpy. No flint or sympy is needed. The work ran in the cloud container (Python 3.13, numpy 2.5). The device VM kills background jobs at 45 s.

    mkdir -p R/arch R/bwork && cd R
    tar xzf <work/note9-check/scratch/archive-research-work.tgz> -C arch     # or use archive/Codex/2026-11-08/.../work
    tar xzf <work/note9-check/scratch/bwork-B5-snapshot.tgz> -C bwork
    sed -i "s#^ARCH=Path(r'C:.*')#ARCH=Path('$PWD/arch/research/work')#" bwork/B5_sixplane_11_sizes.py
    export N9_ARCH=$PWD/arch/research/work N9_BWORK=$PWD/bwork PYTHONPATH=$N9_ARCH:$N9_BWORK
    cd <work/note9-check/scripts>
    # replays (§1)
    (cd $N9_BWORK && python3 -B B5_fourspan_scalar.py)                          # 38
    for l in 400 110 310 220; do python3 -B replay_prior.py $l; done           # 70 75 116 490
    (cd $N9_BWORK && python3 -B B5_fourspan_cluster_five.py 15 0 1)            # 672  (~10 min)
    (cd $N9_BWORK && python3 -B B5_raw_hook_replay.py)                         # 358, det 252
    (cd $N9_BWORK && python3 -B B5_raw_fourbridges.py 45 465 1)                # 362
    python3 -B n9_target_count.py; python3 -B n9_cluster_pivots.py
    # product test (§3)
    python3 -B n9_phi_driver.py 6 89801; python3 -B n9_phi_driver.py 6 89803   # hook fibre tensors
    python3 -B n9_project_run.py phi_hook_6_89801.pkl 0                        # labels, parity, residuals
    python3 -B n9_later_test_deg.py phi_hook_6_89801.pkl 0 6                   # degree 6: no failures
    python3 -B n9_later_test_deg.py phi_hook_6_89801.pkl 0 10                  # degree 10: 18 failing weights
    python3 -B n9_later_test.py phi_hook_6_89803.pkl 0,1,2
    python3 -B run_fibre_scan.py hook 0 1                                      # 2485 products
    python3 -B n9_parity_check.py 89801
    # mechanism (§4)
    python3 -B n9_so2_test.py 89801 0; python3 -B n9_so2_test.py 89803 1        # X+Y=0, lambda=1
    python3 -B n9_chiral_so2.py 89801 2 symmetric; python3 -B n9_chiral_so2.py 89801 2 alternating
    python3 -B n9_high_angular.py 89801
    python3 -B n9_nonangular.py 89801 0; python3 -B n9_nonangular12.py 89801 0
    python3 -B n9_nonangular_ang2.py 89801 0 8; python3 -B n9_nonangular_ang2.py 89801 0 12
    python3 -B n9_chiral_dump.py 89801 1 symmetric; python3 -B n9_sym_dump.py 89801 2
    for d in 8 12; do for a in ang2 ang4; do python3 -B n9_nonangular_generic.py 89801 0 $d phi_symmetric_89801_all.pkl $a; done; done
    python3 -B n9_later_test_deg.py phi_sym_89801.pkl 0 10                     # control: no failures
    python3 -B n9_restore_test2.py 89801 500 300 100 40                        # rank 82 -> 83
    python3 -B n9_restore_test3.py 89801 500 300 100 40 top=5511               # in span separately

All outputs are in `results/`. `results/n9_results_summary.json` collects the key numbers. SHA-256 of inputs, scripts and results: `SHA256SUMS.txt` in this folder, which includes the input hashes in `results/input_hashes_cloud.txt`.
