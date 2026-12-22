# REPORT-D-0001: fresh route on the two-loop class — verdict (b)

Track D (Claude worker), INSTR-D-0001, 20 Nov 2026, 08:20Z–09:50Z. Single agent; nothing here is audited.

## Verdict

**(b) Progress, no decision.** No value of [A_2], of any detector reading, or of the cancellation question was obtained.

The route I pursued (Route 1 of the plan note) turned out to be, in substance, the theorist's **S3 two-normal plane prescription**. S3's identity f_9(r_9 A_2) = (f_9 s_9)(B_perp) is the "S3 matched primitive" that A19–A22 already price, so this route gives **no cost reduction**; I corrected my attribution in NOTE-D-0001-3. What the instruction adds is a set of independent checks of the premise that every S3-based measurement rests on: that the plane prescription preserves the Ward identities exactly, so that the anomaly equals s_9 of a residue-built plane primitive.

1. **(conditional on P_int) A realization and proof.** The plane prescription can be written as a genuine weighted integral of the *strict* 11D integrand, with weight [det Gram(P_W l_1, P_W l_2)]^(-eps) over R^11 x R^11. Here W is the normal space of a nondegenerate momentum plane H, of dimension N = 11 - dim H. For N >= 2 the weight is invariant under all GL(2,Z) loop relabellings and all external shifts, scaleless integrals vanish, and all numerator algebra holds exactly pointwise. So every on-shell SUSY and BRST Ward identity holds exactly for all eps, given P_int. P_int is the premise that the strict CJS integrand obeys the Ward identities up to relabelling, shifts and scaleless terms; it is the same as S3's "strict edge-collapse Ward identity". The weighted integral equals S3's normal Wishart continuation (moments checked).
2. **(checked, exact) First calibration of the S3 mechanism on a known nonzero anomaly.** In the 4D massive VVA triangle the plane prescription keeps both vector identities and the anomaly-free axial identity exactly. The S3 recipe then recovers the ABJ anomaly from the residue-built remnant alone, with no finite part of any loop integral: -8 pi^2 eps^{mu nu k1 k2}, which is 1/(2 pi^2) after the (2 pi)^4 and equals 2M T_P^(2) exactly.
3. **(checked, exact in eps) First two-loop, odd-dimensional calibration, with the I8 structure: no one-loop UV poles and a simple overall two-loop pole.** The test is the gauge Ward identity of two-loop QED_3 vacuum polarization at zero momentum.
   - **Plane prescription, N = 2:** the identity holds **identically in eps**. Self-energy and vertex graphs (each about 0.67 pi/eps) cancel exactly.
   - **N = 1 continuation:** the identity fails, by -2 pi/9 on the plane components.
   - **Strict covariant ("ambient", S3's reference) prescription:** the identity fails by a local photon-mass term (2 pi/5) delta^{mu nu}.
4. **(checked) Independent confirmation of S3's normal-Wick multiplier** H_{l1} + 2 sum_{a<=l2} 1/(2a-1) on all GL2 types through h = 6.
5. **(proved for the natural continuations; heuristic in general) The N = 1 obstruction.** On a ten-plane, det Gram vanishes identically. A Wishart continuation violates the pointwise relation uv = w^2 at O(eps): E[uv - w^2] = -2eps(1-2eps) det K. The component continuation breaks inverse-propagator consistency, and item 3 shows the resulting Ward failure. A general no-go is heuristic, by a subtractive-Euclid argument on bouquet orientations.
6. **(conditional) Location principle.** Item 1 implies that the matched pure anomaly is absolutely exact on every nondegenerate plane of dimension <= 9, at all multiplicities. This matches the memo's "pure nine-plane graph lemma" and P5, here without torus premises. Hence cancellation requires the absolute class of O to vanish on all such planes. An absolute nonzero of O there would exclude cancellation. Absolute information about a cancelling anomaly can only appear on ten-planes or degenerate planes, which is exactly where O is known to be absolutely nonzero (P3; degenerate H_R) and where no symmetric prescription exists (item 5). This is consistent with cancellation; it decides nothing, and it explains why B9.3 and A must read nine-plane degenerations.

## Plan note and route

- Plan: `outbox/NOTE-D-0001-1.md` (08:41Z). Three routes, ranked: (1) a symmetric but plane-dependent regulator, (2) the holomorphic twist as a partial-SUSY regulator, (3) G1 foundations for S3.
- Interim notes: `NOTE-D-0001-2.md` (results of Route 1; its novelty claims are superseded) and `NOTE-D-0001-3.md` (attribution to S3, and what is added).
- Theory, with full statements, premises and proofs: `work/THEORY-D1.md`. Main pieces: Lemma 1 (invariances, proved), Lemma 2 (structure and N = 1, proved), Theorem A (conditional on P_int), Lemma 3 (comparison, conditional on P_cmp), C1–C4, §6/6b/6c calibrations and §7 risks.
- Route 2 kill test (is the twisted image of the R^4/C∧I_8 supervertex Q-exact?) was **not resolved**. The abstract of Raghavendran–Saberi–Williams (arXiv:2111.03049, CMP 402 (2023) 1103) does not address anomalies or higher-derivative deformations. Metadata only, no PDF copied.

## Status labels

| Item | Status |
|---|---|
| Lemma 1 (invariances of the weight), Lemma 2 (Wishart/projector moments, N = 1 degeneracy) | proved; moment formulas checked exactly |
| Theorem A (exact Ward identities on H, N >= 2) | conditional on P_int |
| Lemma 3 (GR - BV = ambient local + plane remnant from residues) | conditional on P_cmp (the matched scheme is a covariant dimensional scheme); proof sketch |
| C1 absolute plane zero of A_2; C2 necessity of the absolute plane zero of O | conditional on P_int, P_cmp; agrees with the memo and P5 |
| C3 location principle | follows from C1 and item 5 |
| C4 = S3 unmarked measurement | not new (theorist; A19–A22) |
| VVA calibration; QED_3 two-loop calibration; multiplier check | checked, exact |
| General N = 1 no-go | heuristic |

## Replay

Python 3.13 with sympy 1.14.0. Heavy runs were done in my own cloud sandbox; `gr_identities.py` and `normal_wishart.py` were also replayed on the device with identical hashes. All files are in `work/`; their hashes are in `work/SHA256SUMS.txt` (sha256 4f7aab07…).

| Script | Purpose | SHA-256 (script) | Printed result hash | Time |
|---|---|---|---|---|
| vva_gr.py | VVA in GR and iso; Ward identities | c726f15e… | edef2bda… | 20 s |
| vva_remnant2.py | remnant formula from residues (correct linearization) | 68d273a1… | a677bb82… | 60 s |
| vva_detector.py | ABJ anomaly from residues alone (S3 recipe) | 473159f1… | 42617932… | 90 s |
| gr_identities.py | random-projector moments, N = 1 Gram, degeneration h(t) | 2147cfe5… | b5f884c7… | 1 s |
| normal_wishart.py | S3 multiplier; E[uv - w^2] at nu = 1 - 2eps | 11d57600… | 7305bb63… | 5 s |
| qed3_twoloop.py | two-loop QED_3: ambient, plane N = 2, plane N = 1 | 979abc6c… | 5475c063… | 90 s |
| qed3_diag.py | per-diagram cancellation in plane N = 2 | bfda27b0… | 77a2fdc7… | 120 s |

`vva_remnant.py` (single-direction formula) is superseded. It agrees on this toy only because no transverse-quartic term has a residue.

**Inputs read (read-only):** PROTOCOL, STEERING, DIGEST; `work/two-loop-strategy/TWO-LOOP-STRATEGY.md` and `TWO-LOOP-PROOFS.md` (sections "An unmarked two-loop measurement…", "Degenerate momentum planes"); the paper-3 draft (intro, anomaly, remains); REPORT-A-0013, -0016, -0019/20/21 (headers); REPORT-B-0009 §B9.3; the strategy audit (P2, P3, P5 lines); AUDIT-paper3-g3b (S3 lines).

## What is not claimed

- No anomaly value and no detector reading. No statement about cancellation beyond the conditional implications C1–C3.
- No cost reduction for the decisive measurement.
- P_int is not verified for CJS. The toys test the mechanism, not the supergravity integrand.

## Successors (ranked)

1. **Test P_int on CJS itself (cheap, load-bearing for every S3-based measurement).** Run a one-loop five- or six-wave supersymmetry Ward identity with a tensor numerator, then a two-loop four-wave BRST/SUSY identity, in the plane prescription. Use A5/A12's strict rules, and compare with the ambient prescription, which should fail by local terms (as in QED_3).
2. **P_cmp / G1 for S3.** Write the S-matrix comparison lemma (equal cuts and lower data ⇒ the difference is the S-matrix of a local deformation) for the project's strict projected prescription and for the plane prescription. This removes the remaining premise between "plane Ward identity" and "f(A_2) = (f s_9)(B_perp)".
3. **Route 2 kill test.** Determine whether the minimal-twist image of the R^4/C∧I_8 supervertex is Q-exact in twisted 11D supergravity (RSW). If it is not, tw[O] lives in an E(5,10)-type local cohomology and can be compared with a twisted two-loop anomaly. If it is, the twist is blind.
4. **Absolute plane test of O (decisive in one direction under P_int, P_cmp).** Any absolute nonzero witness of O on a nondegenerate plane of dimension <= 9 excludes cancellation without torus or string premises. This is B9's open string-independent question; the cheapest candidates are lower-dimensional nondegenerate planes carrying more waves than independent momenta.
5. **Two-loop calibration with a genuine anomaly class in odd D** (for example a toy with a rigid symmetry and nonzero H^1 at two loops), to test the S3 read of a *nonzero* two-loop class, not only a removable breaking.
