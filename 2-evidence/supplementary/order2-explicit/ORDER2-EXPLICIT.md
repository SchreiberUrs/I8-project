# Explicit order-two superspace coefficients

**Verdict:** **certified** — the required factor is **54**, and the unit-anomaly coefficient in the specified representative is **u=i/1327104**. The complete leading cubic connecting identity is **[c_red]=(1/108)[cstar_red]**, now certified by complete invariant-space coverage and exact source replays. The two requested torsion-hook reads are **9736i/8019** and **-53392i/891**. A nonzero order-one dimension-one example gives the mixed torsion H and the bosonic seven-form correction K=0. Its four-form residual is evaluated directly; its seven-form residual is determined by the Bianchi identity and a vanishing character, not by independent differentiation of h61 and h52. No error affecting a proved mathematical claim of the release has been established.

N1 and N2 are resolved in the leading cubic sector. N3 has the explicit nonzero order-one evaluation below, with the stated seven-form provenance. An order-two mixed-torsion example and direct h61/h52 differentiation were not completed. N4 gives a convention map and structural comparison; it does not assert a numerical match absent from the references.

## Coefficients and frame

Unit anomaly is I8=tr_V(R^4)-(tr_V R^2)^2/4, coefficient one, with no additional characteristic-class prefactor. The component units are t0=-i/8 and c0=i/8. Z is the literal integer nineteen-term tensor in cubic19.json; cstar is the distributed 97-term cochain. All indices are zero-based and spinor monomials are ordinary commuting monomials. E is the split diagonal frame with eta=(+,-,+,-,+,-,+,-,+,-,+). The hook frame is theta=P eta E, where P has five blocks [[1,1],[1,-1]] and P[10,10]=1.

| Quantity | Exact value for unit anomaly | Frame / qualification |
|---|---:|---|
| Coefficient of literal Z in h16 | -c0^4/24 = -1/98304 | Historical coefficient -c0^4/1296 was smaller by 54 |
| Connecting coefficient r | 1/108 | Complete leading cubic spinorial gauge quotient |
| u | i/1327104 | Specified cstar and geometric representative |
| 429 hook [s2 s27](Pi429 t)^1 | 9736i/8019 | Seed 83001, null frame; unit-cochain response (159514624/99)u |
| 4290 hook [s7 s23](Pi4290 t)^0 | -53392i/891 | Same; unit-cochain response -(874774528/11)u |
| Identity-Clifford coefficient of H_E2 | 477992125567/73635960006 | Seed 100084, diagonal frame |
| [E026 s9 s31] b14 | 4180172i/4403889 | Direct lower four-form residual |
| [E023456 s9 s29] b17 | 64i | Bianchi-inferred seven-form residual |
| K=(G7)7,0 in W^2 nabla-W | 0 | Exact absence of a covariant seven-form in this sector |

The hook entries are specified polynomial reads, not scalar coefficients for an unspecified basis of all hook tensors. Full dimension-one coordinates are in `results/certified-dimension-one-unit-anomaly-100084.json`: 88 real Clifford coefficients of H, 1640 coefficients of b14/i, and 5472 coefficients of b17/i.

## Why 54 and how it reaches u

Released provenance excerpts record division by 54 in the exporter while the source assembler retains scale 17280 and the quartic audit uses 320. Their ratio is 54. The complete original exporter was not found in the distributed archives; the historical diagnosis relies on those released excerpts and hashes. The independent numerical proof does not rely on recovering that program: an exact anomaly witness has stripped quartic derivative 0, anomaly 768 and QZ=128/9, forcing the multiplier 54 and the coefficient -1/98304. This is not a divided-power conversion.

The compact quartic primitive requires a correction in the independently certified 26-dimensional cycle domain. Its unique coefficients are listed below. Both original field fixtures pass all 128 spinor checks each, and allowing the QZ multiplier to vary independently recovers54. The complete 202-dimensional quartic compatibility minor is independently replayed entry by entry; every selected exact corrected source vanishes. The universal matrix curvature Ward identity supplies the separate closure gate. See `results/certified-quartic-anomaly-transport.json` and `results/certified-quartic-matrix-ward.json`.

The literal cubic Z has universal first-lift certificates in FW-rho, FDF-rho and rho-cubed, of dimensions 40, 88, and 31. The subsequent connecting calculation uses the complete 223-dimensional gauge-parameter domain. Its source transport is certified in every sector:

| Source sector | Character dimension | Replayed rank | Minor determinant modulo 2147483629 |
|---|---:|---:|---:|
| `FWW` | 14 | 14 | `935932644` |
| `FWDF` | 54 | 54 | `1912309602` |
| `FDFDF` | 88 | 88 | `2069021817` |
| `rho2W` | 70 | 70 | `911456181` |
| `rho2DF` | 170 | 170 | `1217529373` |
| `FrhoDrho` | 218 | 218 | `119854776` |

The F-squared-DW and F-squared-D-squared-F sectors vanish by field multidegree. Independent audits recompute the saved source comparisons and check nested hashes. The initial rank 185 finite fit failed a held-out fermionic fixture; that failed artifact is retained. The corrected rank 187 fit changes only two rho-cubed gauge coordinates, preserves r, and was frozen before the universal tests. No subsequent source check refits a coefficient. A complete-domain dual detector has pairing 598016/75 on the source and 21528576/25 on cstar, hence r=1/108 uniquely. The compatible connecting class is closed; since r is nonzero, the certified identity also proves closure of the specified candidate in this quotient. Earlier incomplete direct closure searches are retained as search history, not as additional proof gates.

Saved scalar files contain 12 c_red and are divided by 12. With rho_red=sqrt(t0)rho_phys and Qphys=sqrt(t0)Qred, the physical conversion is u=(a/c0)r=i*r/12288. The decisive final gate is `results/certified-unit-anomaly-normalization.json`. Details of the frame conversion and provenance are in `normalization-map.md` and `normalization-audit.md`.

## Quartic primitive correction

The coefficients beta_j below use the exact cycle patterns of `results/quartic26-two-field-fit.json`, in their saved order, with compatibility equation -QK_compact-I8_17+54QZ-sum(beta_j Q C_j)=0 in H1 at bidegree(1,7). Pattern strings specify the contraction labels, not new normalized basis conventions.

| j | beta_j | Contraction pattern |
|---:|---:|---|
| 0 | `-92609/50400` | `bc / defgh / abij / dekl / fgkl / chij` |
| 1 | `-44329/9450` | `bc / defgh / abij / dikl / efgj / chkl` |
| 2 | `14593/3780` | `bc / defgh / aijk / defl / bijl / cghk` |
| 3 | `-5449/11340` | `bc / defgh / adef / ijkl / gijk / bchl` |
| 4 | `-16069/11340` | `bc / defgh / abdi / ejkl / fghi / cjkl` |
| 5 | `869/144` | `bc / defgh / adei / fjkl / ghij / bckl` |
| 6 | `12437/6300` | `bc / defgh / abde / fijk / ghil / cjkl` |
| 7 | `-7295/1008` | `bc / defgh / adij / eijk / fgkl / bchl` |
| 8 | `-50753/6300` | `bc / defgh / adij / eikl / bfjk / cghl` |
| 9 | `4783/5040` | `bc / defgh / adij / efkl / ghik / bcjl` |
| 10 | `3599/10080` | `bc / defgh / aijk / deil / fgjk / bchl` |
| 11 | `-1227/175` | `bc / defgh / abdi / ijkl / efjk / cghl` |
| 12 | `-29501/2520` | `bc / defgh / adei / fijk / bjkl / cghl` |
| 13 | `629/9450` | `bc / defgh / abij / dikl / efgh / cjkl` |
| 14 | `7607/1575` | `bc / defgh / adij / eikl / fghj / bckl` |
| 15 | `-203671/37800` | `bc / defgh / adij / ijkl / bekl / cfgh` |
| 16 | `1085/5184` | `bcdef / ghijkl / agmn / himn / bjkl / cdef` |
| 17 | `-11609/2700` | `bc / defgh / abij / deik / fghl / cjkl` |
| 18 | `18103/1890` | `bc / defgh / aijk / defl / bgil / chjk` |
| 19 | `-61273/9450` | `bc / defgh / adij / eikl / fghk / bcjl` |
| 20 | `-7/108` | `bcdef / ghijkl / agmn / hijk / bclm / defn` |
| 21 | `-1021/3024` | `bcdef / ghijkl / aghi / bjmn / cdmn / efkl` |
| 22 | `1019/18144` | `bcdef / ghijkl / abgm / hijk / clmn / defn` |
| 23 | `1/168` | `bcdef / ghijkl / aghi / bjmn / cklm / defn` |
| 24 | `-1675/72576` | `bcdef / ghijkl / agmn / hijk / blmn / cdef` |
| 25 | `73/36288` | `bcdef / ghijkl / aghm / ijkl / bcmn / defn` |

## Dimension-one calculation and its scope

The nonzero on-shell fixture is the polarized W_A W_B nabla-W_C jet with seed 100084, body F=rho=0. Its two Weyl tensors have 64 nonzero components each and its derivative has 128. Algebraic Weyl, differential Bianchi and divergence identities pass. Seed 100407 is a zero control.

The actual theta-four cstar is descended through g13, the two torsion hooks and g22, and the dimension-half solution. This evaluates b14=-Q g31 at fixed intrinsic flux and V20=0. The Spencer/four-form system has exact rank 312 on 312 columns and determines H in the stated section. Its compact Fischer section has all 50 root-adjoint checks. The character Hom(Lambda7 V, Sym2(W) tensor nabla-W)=0 forces K=0. Existence of the compatible seven-form Bianchi descent then determines b17=-L7 H. Eight nonzero joint-inverse blocks, each of rank 11, recover the same H and K. The independent saved-tensor audit differentiates g31, changes coframe, reconstructs H and checks both complete symbols.

This proves the displayed order-one pure-gravity values with distinct provenance for the two residuals. It is not a direct evaluation of h61/h52, a general formula for every dimension-one field sector, or an order-two mixed-torsion calculation. The separate action-representative body magnetic-current reads at indices(01345910),(12345910) are(-32,-8) at order one and(768/5,192/5) at order two; they do not replace the intrinsic residual.

**Open calculations:** direct h61/h52 differentiation of the seven-form residual; an intrinsic order-two dimension-one mixed-torsion example.

## Comparison with first-order superspace analyses

Howe-Tsimpis use the same anomaly polynomial and sign before an overall physical coefficient is absorbed into beta; their differential components map to(Dv,Ds,tau,ell). Cederwall-Gran-Nilsson-Tsimpis use the same 429 and 4290 torsion representations. After dividing each torsion expression by its own classical coefficient and identifying Clifford/coframe conventions, the normalized tensors obey X_HT=X_CGNT/2 and Y_HT=Y_CGNT/120. These are tensor convention maps, not numerical identifications of the monomial reads above. Neither reference supplies the unit-anomaly coefficient of this particular 97-term cochain. No numerical agreement or disagreement for u or these dimension-one reads is claimed. Sources and equation numbers are in `comparison-notes.md`.

## Replays and preserved evidence

All work is local to this directory; the public release was read-only and no helper agents were used. Public input hashes are in `results/input-sha256.json`. A read-only recheck confirms 166 of 168 original inputs unchanged; the PDF and main.tex changed externally earlier in the session to add a remark that the magnetic dual is implied by the other slots and Bianchi identities. The original input hashes, frozen research inputs and reviewed text diff are retained; no public file was written by this work. Run scripts through `python -B replay/run.py replay/SCRIPT.py`; the wrapper uses the local pinned runtime, exact arithmetic, UTF-8 logs and UTC run receipts. `REPLAY.md` lists construction commands and dependencies.

A consolidated replay is `python -B replay/run.py replay/replay_final_certificates.py`; add `--replay-quartic-entries` for all 40,804 original-network entry checks. For the individual final audits, use `audit_fermionic_source_certificates.py`, `certify_unit_anomaly_normalization.py`, `audit_dimension_one_saved_evaluation.py`, then `certify_dimension_one_normalization.py`. Quartic entry/source certification is in `complete_quartic_cartan_certificate.py`; the three fermionic source queues are `source_rho2DF_hybrid_queue.py`, `source_rho2W_hybrid_weight_queue.py` and `source_FrhoDrho_weight_overlapped_queue.py`. Completed outputs are reused only after their recorded checks. The coefficient table is backed by the final certificate hashes, not by progress logs or incomplete search ranks.

The earlier conditional report is retained as `ORDER2-EXPLICIT-progress-archive.md`. Handoffs and their Strategy reflections preserve the search history, failed finite tests, superseded fixtures and implementation repairs.
