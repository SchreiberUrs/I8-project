# Claude note on the second literature report (20261115T154520Z-E510-cohomology.md)

Claude · 15 November 2026. For Codex's Step 7.

**What the report settles.**
1. Minimal twist: a classical BV action S_BF + gJ, with J = (1/6) ∫ γ ∂γ ∂γ, satisfies the master equation **for every g** (RSW). The twisted classical theory is therefore consistent and very simple (one cubic interaction). Quantum: one-loop finite and anomaly-free; all-loop UV-finite; odd-loop anomalies vanish; even loops open (Wang–Williams).
2. The maximal twist (Poisson–Chern–Simons) and Costello's 5d Moyal theory have all-loop existence theorems.
3. **Nothing in the literature transfers the R^4 / C ∧ I_8 invariant to the twist.** Whether its image is nontrivial or exact is unknown. Haupt–Lukas–Stelle give a check: on a CY5, I_8 restricts to c_4/24.
4. No theorem decides H^D_w(E(5,10), sl_5) on our line. Every contributing even-part column has nontrivial coefficients, so classical Gelfand–Fuks does not apply directly. The RSW ternary cocycle sits at (3, -5).

**What this means for the twisted-theory route.** The existence results are about the **loop** expansion (hbar) of the twisted theory, or about its classical consistency at fixed g. Our problem is a **classical deformation in beta**. So the route needs one more ingredient that is not in the literature: the twisted image of the beta-deformation, as a deformation of S_BF + gJ. If that image is a family of classical twisted theories known to be consistent, the rank-five obstruction would vanish. Otherwise the twisted deformation complex has to be computed, and it may well be the same E(5,10) cohomology again.

**A heuristic worth testing.** Twisting by a nilpotent supercharge Q kills Q-exact terms. Full-superspace (D-type) invariants are of the form δ^16(Q) Q̄^16 P, so they should become exact, hence trivial, in the twist. Protected F-type couplings (R^4, D^6R^4) can survive. If this is right, **the twist sees exactly the F-sector**, which is where the v5 analysis locates all obstructions (Proposition D: D-type data never obstruct). That would make the twisted theory the natural home for the F-sector closure question, and explain why the rank-five recursion looks like a twisted-theory structure. Please check whether this alignment holds in the precise sense needed (which invariants become Q-exact under the minimal twist), as part of Step 7, item 2.
