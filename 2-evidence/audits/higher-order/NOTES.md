# NOTES — higher-order audit (audit-higher-order, Claude Opus session)

Started 2026-11-30 17:25Z. AI agents under human direction.
Labels: proved / checked / reported / forecast / heuristic / conditional / open.
Computations run in this session's cloud workspace (separate shell), not on the notebook,
except trivial file reads/writes in this folder.

## Reading order (record of independence)
1. Prompt; CLAIMS.yaml entries T2-counting, T2-class-equation, T2-higher-order-witness,
   T2-order-four-condition, T2-order-four-screens (the claim statements themselves are
   the object of audit, so they were read first).
2. Paper src sec-setting.tex (conventions: s=(S0,.), sS1=0, sS2=-1/2(S1,S1), O=(S1,S2);
   "positive Slavnov-curvature convention"), sec-equation.tex §3.1-3.3 (lines 1-69).
   A grep hit showed the first lines of Prop 3.9/3.10 statements (same as CLAIMS).
3. G1 audit, item G1.1 (counting, class equation).
NOT yet read: §3.4 body/proofs, RESPONSE-005/007, scripts. Own derivations come next.

## D1. Own derivation — counting (before reading §3.4 body / RESPONSE-005/007)  [proved, by hand]
T2-counting (audited, G1.1): graph with L light loops, insertion order j in beta contributes at t^{3L+2j}, t = hbar^{1/3},
beta = b (hbar kappa^2)^{2/3}.  Put q = (hbar kappa^2)^2 (two-loop factor). Then beta ∝ t^2, q ∝ t^6,
beta^3 = b^3 (hbar kappa^2)^2 = b^3 q (matched ray).  "Order n" = beta^n ∝ t^{2n}.
t^{3L+2m} = t^{2n}  <=>  3L + 2m = 2n  <=>  9L + 6m = 6n (multiply by 3; = relative weight: loop 9, beta 6). Agree.
Consequences for INTEGER n: 3L = 2(n-m) => L even, m = n - 3L/2. L=2: m=n-3 (first at n=3, m=0; n=4 one S1).
L=4: m = n-6 (first at n=6). L odd only at half-integer n (one loop at t^3, t^5, t^7 = n=3/2,5/2,7/2);
their self-brackets enter at integer n as part of the L=2 breaking (e.g. (G1^(3),G1^(5)) at t^8).
Note: "L is even" holds for integer n only (one-loop terms exist at half-integer orders). [minor wording point]

## D2. Own derivation — Jacobi consequences [proved, by hand]
Convention (paper sec-setting): s = (S0,.), sS1 = 0, sS2 = -1/2 (S1,S1), O = (S1,S2), antibracket of ghost degree +1.
Shifted degree sigma(F) = gh(F)+1 makes (.,.) a graded Lie bracket:
 (F,G) = -(-1)^{sigma_F sigma_G}(G,F);  (F,(G,H)) = ((F,G),H) + (-1)^{sigma_F sigma_G}(G,(F,H)).
(Valid for Lorentz-invariant local functionals: Grassmann parity = gh mod 2 there, since spinorial
 fields have parity = gh+1 and occur in even number.)  S0,S1,S2 odd (sigma=1); O, C even (gh 1).
 1/2(P,P), P=S0+bS1+b^2S2:  1/2(S0,S0) + b sS1 + b^2(sS2+1/2(S1,S1)) + b^3 (S1,S2) + b^4 1/2(S2,S2)
   = b^3 (O + b C)   [given (S0,S0)=0 and the lower eqs].
 Odd P: (P,(P,P)) = 0  (Jacobi: 3(P,(P,P))=0).  Coefficients of (P, b^3 O + b^4 C) = 0:
   b^3: sO = 0;  b^4: sC + (S1,O) = 0;  b^5: (S1,C) + (S2,O) = 0;  b^6: (S2,C) = 0.
 Direct checks:
   sO = (sS1,S2) - (S1,sS2) = 1/2 (S1,(S1,S1)) = 0.
   (S1,(S1,S2)) = 1/2 ((S1,S1),S2) = -(sS2,S2);  sC = 1/2[(sS2,S2) - (S2,sS2)] = (sS2,S2)
     [(S2,sS2) = -(sS2,S2): odd/even pair]  => (S1,O) = -sC.  ✓
   (S1,C) = 1/2[((S1,S2),S2) - (S2,(S1,S2))] = 1/2[(O,S2) - (S2,O)] = -(S2,O)  [(O,S2) = -(S2,O)]. ✓
   (S2,C) = 1/2 (S2,(S2,S2)) = 0. ✓
 Sign dependence: with s' = (.,S0) one would get s'C = -sC on ghost-one C, so "(S1,O) = -sC" is
 convention-dependent; it is correct for the paper's s = (S0,.).
 Witness: q = beta^3/b^3 on the ray. 1/2(P,P) + q M2 = (beta^3 - q b^3)(O + beta C) = 0.
 (P, M2) = -b^3 beta^{-3} (P, 1/2(P,P)) = 0 coefficientwise (orders beta^0..beta^3 of (P,O+beta C)):
   sO=0; sC+(S1,O)=0; (S1,C)+(S2,O)=0; (S2,C)=0 — exactly the four identities. ✓
 Gradings: O gh 1, weight 6+12 = 18 = 9*2 (L=2,m=0,n=3). C gh 1, weight 24 = 18+6 (L=2,m=1,n=4).
 Remark (own): given 1/2(P,P)+qM2 = 0 on the ray, (P,M2)=0 is implied by Jacobi; the two identities
 are not independent. The witness shows consistency of the formal constraint system, nothing more.

## D3. Own derivation — order four [proved under the stated hypotheses, by hand]
Gamma = S0 + b S1 + b^2 S2 + (one loop, grades 3,5,7) + (two loop, grades 6,8) + local counterterms
(grade 6: q B18, containing b^3 S3; grade 8: q beta B24, containing b^3 S4).
K = 1/2(Gamma,Gamma). Grade 8 (t^8), units q beta = beta^4/b^3:
  classical  beta^4 [sS4 + (S1,S3) + 1/2(S2,S2)] -> b^3 C (+ parts of sB24, (S1,B18))
  two loop   s G2^(8) + (S1, G2^(6)) + (G1^(3), G1^(5))   =: A_{2,1} (local after restoration, QAP)
  counterterm cross term (beta S1, q B18) -> (S1,B18) with coefficient 1 (1/2 * 2, symmetric on gh 0)
  => K_8/(q beta) = A21 + (S1,B18) + b^3 C + s B24 =: R24 + s B24.  Matches the claim.
sR24 = 0: s(S1,B18) = (sS1,B18) - (S1,sB18) = (S1, A2 + b^3 O); b^3 sC = -b^3 (S1,O).
  => sR24 = sA21 + (S1,A2). WZ identity (Gamma,K)=0 at grade 8 with lower curvatures (grades 2..7) zero
  and B18 = 0, S3 = S4 = 0: s(A21 + b^3C) + (S1, A2 + b^3 O) = 0 => sA21 + (S1,A2) = 0. So sR24 = 0. ✓
Ambiguity: B18 -> B18 + H, sH = 0 (gh 0, wt 18). R24 -> R24 + (S1,H); s(S1,H) = 0; H = sK gives
  (S1,sK) = -s(S1,K) exact, so the shift depends on [H] in H^0_18 only. Condition:
  [R24] in (S1, H^0_18,adm) image, i.e. [R24] = 0 in H^1_24/(S1,H^0_18,adm). ✓
Central-line example: L' = L ⊕ Q Z, Z gh 1, weight 24, central. M2' = M2 + beta Z.
  order 3 unchanged; (P,M2') = (P,M2) + beta (P,Z) = 0 (central); R24' = R24 + Z = Z (B18=0 choice);
  [Z] not in im s + (S1,H^0_18) in L' (s, (S1,.) map L into L, Z ∉ L). => order four fails. ✓ (formal)
  Only needs sZ = (S1,Z) = (S2,Z) = 0 (for identities through order 6), not full centrality.

## C1. Own machine check of D2 (before reading §3.4 body / RESPONSE-005/007)  [checked, exact]
own/bv_witness_check.py (my code; run in the session's cloud workspace, copy saved here).
Concrete BV antibracket (Henneaux-Teitelboim left/right derivatives) on a phase space with
x,y (even, gh0), psi (odd, gh0), c (odd, gh1), xi (even, gh1) and antifields; exact rationals.
 A: 3 random triples S0,S1,S2 (gh 0, NOT satisfying relations): universal identities
    (S0,O) = (r1,S2) - (S1,r2);  (S1,O) + (S0,C) = (r2,S2);  (S1,C)+(S2,O) = 0;  (S2,C) = 0;
    (P,(P,P)) = 0 coefficientwise; graded symmetry; wrong-sign control fails as it should.
 B: s = 0 model, (S1,S1) = 0, O,C != 0: identities hold.
 C: S0 = x* c (s != 0), S1 closed, S2 solving sS2 = -1/2(S1,S1) by linear algebra, O, C, (S1,O) != 0:
    sO=0, (S1,O) = -sC, (S1,C) = -(S2,O), (S2,C)=0, 1/2(P,P)+qM2 = 0 (beta^0..6), (P,M2)=0 (beta^0..4).
 Result: 49/49 PASS, 0.8 s CPU.  Replay: python3 own/bv_witness_check.py (needs sympy).

## R1. Reading §3.4, RESPONSE-005, RESPONSE-007 (after D1-D3, C1)
- §3.4 (sec-equation.tex 70-85) and RESPONSE-005/007 agree with D1-D3 in every sign and unit:
  1/2(P,P) = beta^3(O+beta C); sO=0, (S1,O)=-sC, (S1,C)=-(S2,O), (S2,C)=0; R24 = A21+(S1,B18)+b^3 C
  (units q beta); sR24=0 from sA21 = -(S1,A20) and sC = -(S1,O); ambiguity (S1,H18); central line Z.
- RESPONSE-005 §3 order-four classical row in beta units: sT4 + (S1,T3) + C — agrees with D3.
- "weight-18 detectors do not transfer by arity" — RESPONSE-007 evidence: length balance 2+6j = 3E-7
  (order-three paper) gives E = 11 at j = 4 (12-leg cut); 12 conserved momenta can span 11 dims, so the
  nine-plane separator's arity reason (10 momenta span <= 9 dims) does not apply. RESPONSE-007 says
  "by arity alone"; CLAIMS/paper drop "alone". Support: a dimension count about one mechanism, i.e. heuristic.
- Flux model = exploratory/moyal/MOYAL.md M1 (strict plane family): p_n det(k,l)^{2n+1},
  p_n = (6p1)^n/(2n+1)!, "normalized commutator of the plane mode product with multiplier exp(t det)",
  "The exponential is associative because the determinant is bilinear". MOYAL gives J2, J3.
  => the order-four Jacobi polynomial with sinh coefficients vanishes AUTOMATICALLY (associativity) at all
  orders; the screen cannot fail (to be confirmed by own code).
- B4 (release copy loop/two-loop-B/outbox/REPORT-B-0004.md, NOTE-B-0004-1/-2, work/B4_four.py, B4_five.py)
  read for the hypotheses. T2-ward-456 states its hypotheses inside the statement ("Assume ...");
  T2-order-four-screens states them only in the note.

## R2. Replays of the agent's scripts [checked]
Copied into replay/ (structure kept; tar replay-inputs.tar sha256 44db6129...cf88e), run in the cloud
workspace with python3 -I -B:
  check_orders.py      -> output identical to counting-check.json (modulo CRLF). 4 identities asserted.
  order_four_controls.py -> output identical to order-four-controls.json (modulo CRLF).
  B4_four.py, B4_five.py (W=20) run and reproduce B4's (1,11),(6,6),(11,1), -9, [1,0,1,1,2,2,5], rank 4.
Observations on the scripts:
  - check_orders.py models s as the odd derivation d(x)=0, d(y)=-xx on the free associative algebra on
    odd x=S1, y=S2 (supercommutator = suspended antibracket); asserts the four identities. Valid universal
    model (the free Lie superalgebra embeds in it; s agrees with ad S0 on generators). It does not itself
    test 1/2(P,P)+qM2 = 0 (trivial algebra) nor "component gradings" (verbal argument in RESPONSE-005).
  - order_four_controls.py: the four-field "finite_restriction_rank" = len(laurent) is SET, not computed;
    the assertion all(i>=0 or n-i>=0) is the whole content ("two negative exponents cannot sum to nine").
    Flag twists are a formula (12+d//4+d-8, 14-d//4-d) asserted nonnegative. Target 7 = Molien[9]-Molien[5].
    Cayley -9 from B4's own functions. The Jacobi polynomial is coded directly (term(i,j)), not read from
    the Moyal model's code.

## C2. Own flux-model Jacobi check [checked, exact]  own/flux_jacobi_check.py — 17/17 PASS, 8 s
Jacobiator built from plane vectors k,l,m in Q^2 with symbolic p_n; matches cyclic x,y,z form;
J2|p0=1 = -Delta(10p2-3p1^2), J3|p0=1 = -Delta Q (7p3-p1p2) (= MOYAL.md up to orientation);
J4 = 0 identically at (1,1,3/10,3/70,1/280); J4=0 (18 monomial eqs) forces p4=1/280 uniquely;
fixture (1,2,3): p2^2 351/5, p1p3 -36/5, p0p4 -63 in the agent's orientation (opposite sign in
[e_k,[e_l,e_m]] orientation); ordered terms [1020,996,780,-1164,-18660] reproduced.
All orders: sum_cyc sinh(tx)sinh(t(z-y)) = 0 identically. J3 = 0 at sinh values too.
=> FINDING-001 (screen automatic).

## C3. Own W=26 Čech checks under B4's hypotheses [checked, exact / mod p]  own/cech_w26_check.py — 24/24, 11 s
 four fields: h=(W-8)/2=9; Čech map on Laurent monomials (cap 36) rank 82/82, coker 0, H0=10;
   general formula dim H1_h = max(0,-h-1) verified for h in [-8,11]. (W=20: 79/79 as B4.)
 five fields: twists from B4's L0,T0 with L0+T0=W, L0-T0=-2+d/2 (each momentum power adds (1/2,1/2),
   since p = lambda lambda~): W=26 -> (4,14),(9,9),(14,4); BWB on GL5/P(2,3): only H^0 in both sign
   conventions -> H^1 = 0. Angular selection (l in {0,1,2}, l>j, l=j mod 2) -> only (2,0), W-independent.
   S5 Molien via explicit 5x5 matrices: [1,0,1,1,2,2,5,4,8,9,13]; target c9-c5 = 7.
   Direct ranks of S5-symmetric degree-d mass polynomials on random kinematics mod 2^31-1:
     d=6: generic 5, 3D 4 (B4 W=20); d=9: generic 9, 3D 7 (W=26). det G4 = 0 on 3D, !=0 on 4D.
   Cayley: (G^4+G^2)(omega^2/2) empty-mask coefficient = -9 (own 4-site model); G=(L-Lambda)/2 kills
   pair-spin <= 1 sectors; with G=(L+Lambda)/2 one gets 15 (nonzero) but no longer kills spin 1.
 Conclusion: the screens' numbers are correct under B4's hypotheses; the W=26 argument is B4's W=20
 argument with W-dependent numbers changed, and every changed number is reproduced.

## C4. Own order-four model check [checked, exact]  own/order4_model_check.py — 24/24 PASS, 1 s
Concrete BV model (S0 = x* c, S1 closed, S2 solving sS2=-1/2(S1,S1), O,C != 0), random B18, A2 := -sB18-b^3 O,
random A21:  sR24 = sA21 + (S1,A2) exactly (wrong-sign control fails); ambiguity: (S1,H) closed for
closed H, (S1,sK) = -s(S1,K); grade-8 bookkeeping 1/2(Gamma,Gamma)|_{q beta} = (S1,B18)+sB24+b^3 C
(cross-term coefficient 1, b^3 C in q-beta units); central line Z=u (fresh pair u,u*): sZ=(S1,Z)=(S2,Z)=0,
(P,M2')=0 at beta^0..4, order-three value unchanged, 1/2(P,P)+qM2' = q beta Z at order four, and
Z ∉ im s + (S1, closed gh0) in the window (rank 140 -> 141).
All four own scripts + logs saved in own/ (sha256 in final report).

## Final (2026-11-30T17:53Z, from date -u)
- FOLLOWUP-001 (17:52Z) read: timestamps now from date -u; PLAN.md time corrected; no task change.
- Final report outbox/AUDIT-higher-order.md written and sealed (end time in header corrected to 17:53Z, resealed) (outbox/COMMIT-AUDIT-higher-order.txt).
- Verdicts: witness — verified with corrections (minor wording); order-four condition — verified with
  corrections (FINDING-002 should fix); screens — verified with corrections (FINDING-001, -003 should fix).
- No blocking finding; no mathematical error found. CPU used < 1 min (cloud workspace).
- Seal (final, 2026-11-30T17:54Z): cd43623a38a7d5a297424f18dbd4b024db62ed1decabbe26b98b90fdae9389e0  AUDIT-higher-order.md (device copy re-synced with the cloud copy; one sentence on notebook use had been missing).
