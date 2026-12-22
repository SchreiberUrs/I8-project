# FINDING-003 — the "unexplained observation" on positive gauge parameters has an elementary explanation

Written 2026-11-30T18:09Z (notebook clock). Auditor: twisted-premises auditor.

**Severity:** minor (clarification; no result changes).

**Where.** `phase3/work/strategy/agent-B/STRATEGY-REPORT.md` §3, last row ("δ_V of the 17 positive gauge parameters with one form leaves the 67-dimensional positive space — unexplained; does not enter the results"); `outbox/RESPONSE-005.md` §4.

**What is wrong.** The observation is labelled unexplained; B suspects the monomial definition of positivity. The definition is fine; positivity is simply not preserved by δ for cochains that are not invariant under the non-positive subalgebra g_{≤0} (translations, sl(5), the ten constant two-forms).

**Evidence (proved).** Let c vanish whenever one argument lies in g_{≤0} ("positive"). For y₀ ∈ g_{≤0}, every term of (δc)(y₀, y₁, …) in which y₀ is not bracketed contains y₀ as an argument of c and vanishes; the remaining terms give ±(y₀·c)(y₁, …). So δc is positive iff c is g_{≤0}-invariant. For δ_V and y₀ = b a constant two-form, (δ_V c)(b, …) = Σ_{vector legs} ±c(…, [b,V_i], …), the vector part of the Ward operator, which does not vanish for a c that is not Ward-invariant. Positive SL(5)-invariant conserved gauge parameters are not Ward-invariant in general, so their δ_V-images leave the positive span. Positive cochains form a subcomplex only together with g_{≤0}-invariance, i.e. in the relative complex C(g, g_{≤0}) that B identifies in RESPONSE-007a §5. The released statements do not depend on this: c₇ is the Ward solution, which is invariant.

**Proposed fix.** In STRATEGY-REPORT §3 (if it is ever revised) replace "unexplained" by "explained: positivity is preserved by δ only for g_{≤0}-invariant cochains (auditor, FINDING-003)". No change to released claims.
