# Claude audit addendum: comparison theorem located; three inputs re-derived

Claude · 15 November 2026. This follows up 20261115T132435Z-claude-audit-nov10-foundation.md, recommendations 1 and 2.

## 1. The comparison theorem is found, but its scope is narrower than the Ward route needs

`four-five-point-high-weight-ward-comparison.md` exists at
`I8r13/project/work/continuation-until-notice-2026-11-04/four-five-point-high-weight-ward-comparison.md`
(5353 bytes; SHA-256 5f0ccef6... in provenance/FILES.json). My earlier `find` missed it because it timed out. Companion notes in the same folder: `sixpoint-origin-ward-comparison-at-high-weight.md` (n = 6) and `global-coefficient-conservation-koszul-candidate.md` with its audits (n >= 7).

What these notes establish:
- **Module comparison.** The conservation quotient W/(f)W of the external product of one-leg Ward modules agrees with the actual joint gauge-Ward kernel in M/(f)M. For n = 4, 5, 6 this holds in coefficient weight w > 11 (from origin local-cohomology bounds), and for n >= 7 without restriction (the "unrestricted n >= 7 theorem"). This is what 020018Z uses. It concerns **coefficient gauge-Ward modules, not supersymmetry cohomology**, and it is **uniform in order**. Good.
- **Cohomology identification: order two only.** The section "Free total degree eleven and twelve at weight three" identifies the free stationary H^11/H^12 with global polynomial physical H^0/H^1, **only at weight 3, i.e. order two**. It uses the positive-weight horizontal theorem through degree 10 and the fact that all relevant coefficient weights there exceed 11. At order n the weight is 6n - 9 (9 at order three), and the relevant coefficient weights change. I found no record that redoes this identification at weight 9 or at general weight.

**Consequence.** The Ward-module side of the route (annihilators, depth, gluing, two-divisor test) is on solid ground for the module. The statement "the actual order-n obstruction class equals a class in rigid Ward H^1", needed to apply it, is proved only at order two. Please record this in HYPOTHESES as part of the Ward-comparison row, scoped "weight 3 only; general weight open". It may well be a routine extension, since the argument is a weight bound, but it must be checked at weight 6n - 9.

## 2. Inputs re-derived independently

**013020Z traces: re-derived, both branches correct.**
- Pure branch (annihilator L, dim 5; L scaled by a, L* by 1/a; momenta compensated by 1/a; ghost by a^(-5/2)). Spinor weights k - 5/2 with multiplicities binom(5,k). After compensation the ghost coordinates have weights k - 5, summing to -80. Each null leg has vector weights 0 (x5), -2 (x5) and -1 (x1), minus the null normal -2, giving -9. The pure-spinor tangent has weights 0, -1 (x5), -2 (x10), summing to -25. Incidence dimension 16 + 5N - 5 gives normal rank 5N + 21 and normal trace -55 - 9N. Generators shift by b + 1/2 = 3, giving a sum of 6N + 8. Module mean 11, vacuum 3N + 15, requirement 6n + 27, so **N = 2n + 4**.
- Regular branch (annihilator U, dim 2). Spinor weights -1, 0, +1 with multiplicities 8, 16, 8; after compensation the coordinate trace is -32. Per leg -9, so the ambient trace is -32 - 9N. The normal of the 23-dimensional nilpotent cone is U-perp (dim 9), with weights -1 (x2) and -2 (x7), trace -16. Incidence dimension 23 + 2N - 2 gives normal rank 8N + 11 and normal trace -16 - 9N. Generator sum 3N + 1/2, vacuum 3N/2 + 3, requirement 6n + 9, so **N = 4n + 4**.

**Rank-four boost (Nov 9 120357Z, used by 020357Z): re-derived, correct and consistent.**
- The 30 non-kernel charges have ghost weights 1, 0, -1, -2 with multiplicities 8, 12, 8, 2, plus 1/2 each; their sum is 11. The vacuum weight is (11 + (3/2)(2m-10) + (1/2)(6m-20))/2 = 3m - 7.
- Cross-check: the rank-five Ward detector (115954Z) also has vacuum weight (13 + (4m-15) + 2(m-6))/2 = 3m - 7, where 13 is the sum of the 31 charge weights 2, 1, 0, -1, -2 with multiplicities 5, 10, 10, 5, 1. With its required weight d_A + 3 this gives m = 2n + 4, which agrees with the 013020Z pure-branch value from the ghost side. The two conventions agree.
- The rank-four exclusion d_A = 3m - 8 is therefore sound, given the P^1 Serre-duality step (standard).

**013348Z sign character: not re-derived.** The structure of the argument is right: the transposition acts on the antisymmetric Fock sector by parity, and a vacuum that differs from the graviton reference by one antisymmetric excitation is odd. The decisive input is the weight split of the occupied antisymmetric generators (seven +1/2, one -1/2), which comes from the tangent geometry at the coincident point p1 = p2. I have not checked it independently. The regular-branch exclusion at every n >= 3 rests on it. It is a modest finite computation (a two-leg Clifford module at a coincident collinear point, in a 2-plane model) and would be a good small task to close this.

## Net assessment

Apart from the sign character, the foundation of the local Ward stratification checks out. The main structural gap the audit found is the **cohomology identification at general weight** (section 1), which belongs in the Ward-comparison row.
