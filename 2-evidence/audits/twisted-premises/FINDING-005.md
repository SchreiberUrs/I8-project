# FINDING-005 — scope of the reflection argument (a): it constrains reflection-covariant quantizations and natural functionals

Written 2026-11-30T18:45Z (notebook clock). Auditor: twisted-premises auditor.

**Severity:** minor.

**Where.** Claim T2-twisted-one-loop-gradings (`CLAIMS.yaml` l.769), part (a): "The one-loop ambiguity of the twisted quantization is zero: (a) by the reflection of the topological direction (an L-loop graph has parity (−1)^{L+1}; proved for natural functionals)". Source: RESPONSE-004 §1.2.

**What I checked (proved).** For R: t → −t, a local functional built from operations that commute with pullback along R (wedge products, ∂, ∂̄, d_R, contraction with Ω) is R-odd, because R reverses the orientation of C⁵×R. With the flat-metric gauge fixing ∂̄* + d_R* (d_R* = ±⋆d⋆ contains two Hodge stars and is R-invariant) the propagator, heat kernel and BV kernel are R-odd. A connected graph with V vertices and E = V+L−1 edges then has R-eigenvalue (−1)^{V+E} = (−1)^{L+1}. So one-loop graphs (counterterms and the one-loop obstruction) are R-even and cannot produce a natural local term. In invariant form: R′ = R∘((γ,β) → −(γ,β)) leaves every RSW term (γ∂̄μ, β∂̄ν, β∂_Ωμ, ν^kμ²∨∂γ, γ∂γ∂γ) and γ∧c₄(∂∂μ) invariant, and with the η-scaling a one-loop term has even form count, i.e. is R′-odd. The argument is correct.

**What the text leaves implicit.**
1. The conclusion "the ambiguity is zero" holds among quantizations that are covariant under R (equivalently R′). That the physical (transported) quantization is R′-covariant rests on identifying R′ with the parity of eleven-dimensional supergravity, which RESPONSE-004 §1.2 itself labels heuristic.
2. "Natural functionals": an R-even local cocycle built with dt or ι_{∂_t} is not excluded by the parity count. It is excluded if every local cohomology class has a natural (R-odd) representative (then R* acts by −1 on cohomology and an R-even cocycle is exact). That descent/Künneth property of the topological direction is standard in outline and not proved in the evidence.
Part (b) (the six-leg computation) does not need either point, but needs the gradings and the reduced complex instead; so (a) and (b) are independent in their premises, as the claim says.

**Proposed fix.** In the claim: "(a) by the reflection of the topological direction (an L-loop graph has parity (−1)^{L+1}; proved for natural functionals and an R-covariant gauge fixing; it excludes ambiguities among R′-covariant quantizations, and the identification of R′ with eleven-dimensional parity is heuristic)".
