# ADDENDUM to REPORT-Rrem-complete-F.md — the CE exclusion re-derived (step 3c)

Physical-reads auditor (Fable), I8, 26 Nov 2026, 21:10Z. The sealed REPORT-Rrem-complete-F.md (SHA-256 1c2f7a64…) is unchanged. This addendum
moves step 3c from "replayed only" to **re-derived**. Same rules; other agents' folders unopened.

**Re-derived** (`code/s5_ce.py`, own code; exact arithmetic with sympy, about 5 s). The maps g: {1..4} → {1..4} with g(i) ≠ i fall into six orbits
under simultaneous relabelling, of sizes 3, 6 (the two permutation orbits) and 12, 12, 24, 24 (repeated targets). For each orbit take the alternating
five-leg symbol S_f(y₁..y₄; a) = det(a,k₁,…,k₄)·Σ_{g∈orbit}∏_i (y_i·k_{g(i)}). Its Chevalley–Eilenberg differential on five divergence-free vectors and
one one-form is

    δS(x₁..x₅; a) = Σ_{i<j} (−1)^{i+j} S([x_i,x_j], …; a) − Σ_i (−1)^{i+1} S(…x̂_i…; L_{x_i}a),

with the bracket [x e^h, y e^k] = ((x·k)y − (y·h)x)e^{h+k} and L_x(a e^p) = ((x·p)a + (a·x)h)e^{p+h} (one-forms modulo their momentum). The minus sign
on the module term is the dual-module convention.

On eight random integer configurations in five holomorphic dimensions:
- the two permutation-orbit symbols are CE-closed (their columns vanish identically);
- the four repeated-target columns have **rank 4**, so a closed symbol in this sector has zero coefficient on every repeated-target orbit;
- with the opposite module sign no symbol is closed (rank 6). That would contradict the existence of the first-order class, which fixes the convention.

The closed space is therefore spanned by the two permutation symbols. On the stage-8 family they restrict to T₍₂₂₎ and T₍₄₎, and the physical read
−8T₍₂₂₎ + 8T₍₄₎ (file orientation) lies in it. This is the content of stage 8's "four unwanted columns have minor 5669268480". I used my own random
fields, so I did not reproduce that particular number.

**Updated status of FOLLOWUP-002:** steps 2b, 3a and 3c re-derived; 3b reduced to its coordinate-free content (rank 5); still not re-derived: step 1
(spin/P rows of the mixed I₂), and the reported inputs of §4 (shifted valence four, the module and regularity facts, the equivariant primitive) and of
§5 (that the listed values exhaust all allowed quartic primitives).
