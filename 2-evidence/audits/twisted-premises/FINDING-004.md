# FINDING-004 — §9.5 (iv): the stated reason for the vanishing is incomplete, and two of the four assumptions are dropped

Written 2026-11-30T18:45Z (notebook clock). Auditor: twisted-premises auditor.

**Severity:** minor.

**Where.** `I8/1-papers/src/two-loop/sec-state.tex` l.67, item (iv): "the one-loop ambiguity vanishes, by the reflection of the topological direction and, independently, because none of the three Chern–Simons-type classes of the vector-field algebra extends to E(5,10). So, under agent B's assumptions (the reduced complex computes the local cohomology and the regulator respects the gradings), …".

**What is wrong.**
1. Non-extension of the three classes of the form-free block is not by itself the reason. The vanishing also needs H(δ_V) = 0 in the blocks with 2, 4 and 6 forms (there are δ_V-cocycles there, 3 and 1, and they are coboundaries). RESPONSE-004 §1.3 and the claim (stacked system 167/163/4/4) contain this; the paper sentence does not.
2. RESPONSE-004 §1.4 lists four assumptions; the paper names two. Missing: one-loop quantizations form a torsor over this cohomology (existence at one loop from arXiv:2111.03049, Thm 1.4); spanning sets complete by sampling. The claim's note lists all four.

**Evidence (checked).** Own computation, two primes (2³¹−1 and 10⁹+7): six-leg dims 9/83/70/5, δ_V ranks 6/80/69/5, δ_V-cocycles 3/3/1/0, coboundaries from five-leg gauge parameters 0/3/1/0, H(δ_V) = 3/0/0/0; stacked δ: 167, rank 163, 4 cocycles, 4 coboundaries, H = 0; δ_F of the three form-free classes raises the rank of δ_V(two-form block) from 80 to 83. The counts a = 0 (2,228 generators), 2 (138,401) and 4 (2,650,908) were obtained with exhaustive spanning sets; a = 6 and the stacked run used sampled bases of the same dimensions.

**Proposed fix.** "… and, independently, because the six-leg cohomology with even form count vanishes: H(δ_V) = 0 in the blocks with 2, 4, 6 forms, and none of the three Chern–Simons-type classes of the form-free block extends to E(5,10). So, under agent B's four assumptions (the reduced complex computes the local cohomology; the regulator respects the gradings; one-loop quantizations form a torsor; spanning sets complete), …"
