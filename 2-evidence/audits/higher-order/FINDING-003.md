# FINDING-003 — T2-order-four-screens: hypotheses missing from the statement; labels disagree

**Severity:** should fix (statement and label; the numbers are correct).

**Claim / location:**
- T2-order-four-screens, CLAIMS.yaml lines 698-706: statement has no hypotheses; status `proved`; the note says "Uses B4's polynomial, kinetic-depth and stationary-return hypotheses in the supersymmetry-leading sector; does not classify bosonic ghosts or antifields."
- Two-loop paper §3.4, sec-equation.tex line 85: "Cheap screens that passed (checked; …)" — label *checked*; the hypotheses are named ("under B4's hypotheses in the supersymmetry-leading sector").
- Compare T2-ward-456 (CLAIMS line 360), which carries the same kind of hypotheses inside its statement ("Assume the free stationary comparison of CHI9 §4.1, the tree BV elimination of CHI9 §4.2 and the release's kinetic and one-particle normalization. Then …").

**What is wrong.**
1. The four- and five-field statements ("zero cokernel", "the only forbidden angular coefficient … is lifted") are conditional on B4's structural lemmas (K4 Ward line, Laurent overlap with denominators s, t only, flag-bundle presentation of the kernel line, Gram-divisor transport with the boost bound, polynomial helicity locality, generated kinetic depth, stationary return) and hold only in the supersymmetry-ghost-leading sector. As written, the claim statement reads as unconditional. Under the vocabulary of CLAIMS.yaml ("conditional: proved under stated hypotheses"), either the statement must carry the hypotheses (as T2-ward-456 does) or the status should be `conditional`.
2. Label mismatch: CLAIMS `proved` (changed from `verified` on 22 Nov), paper "(checked; …)". One of them should be changed so that both agree.

**Evidence.** Own recomputation `own/cech_w26_check.py` (24/24): every W-dependent number is reproduced (mass degree 9, Čech map rank 82/82, coker 0; twists (4,14),(9,9),(14,4) with H¹ = 0 by Borel–Weil–Bott in either sign convention; only (l,j) = (2,0) forbidden; Molien [1,0,1,1,2,2,5,4,8,9], target 9 − 2 = 7, confirmed by direct ranks 9 (generic) and 7 (3D kinematics) mod 2³¹−1; Cayley coefficient −9). All of this takes B4's lemmas as inputs; it is a transfer of B4's W = 20 argument to W = 26, with the W-dependent quantities changed.

**Proposed fix.** Statement: "Assume B4's hypotheses as in T2-ward-456 (free stationary comparison, tree BV elimination, kinetic and one-particle normalization; polynomial helicity locality, generated kinetic depth, stationary return), in the supersymmetry-ghost-leading sector. Then, at action weight W = 26: at four physical fields … zero cokernel; at five fields … lifted … . (The flux-model item: see FINDING-001.)" Keep status `proved` (conditional statement), or set `conditional`; use the same label in §3.4.
