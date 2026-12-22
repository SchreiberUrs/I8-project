# FINDING-008 · Four-graviton test: which off-shell lift of the Page form

**Severity: nit.**

**Location.** p. 4, §4 first paragraph: "For arbitrary metric jets, F_b = 0 and M_b = ⋆F_b = 0 …".

**What is wrong.** M_b = ⋆F_b (+ fermion bilinears) is one off-shell lift. Elsewhere (§3) the note allows "any compatible off-shell lift", and such lifts can differ by multiples of Euler expressions. Some of these, for example Einstein-equation terms in a seven-form slot, need not vanish at C = ψ = 0. The amplitude is unaffected, since Euler-multiple terms in a first-order action are removable by field redefinition and give zero on-shell. The sealed escape-routes verdict states this caveat explicitly; the note does not.

**Evidence.** `escape-routes/outbox/VERDICT-second-invariant.md`, "Proved, for a regular local component lift" paragraph [checked; seal verified, sha 9da26ca4…].

**Proposed fix.** After "… vanishes for every pure metric configuration." add: "(In this representative. Other off-shell lifts differ by Euler multiples, which do not change on-shell amplitudes.)"
