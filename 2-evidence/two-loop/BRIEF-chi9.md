# Brief: the restricted lower-restoration condition χ₉ for the two-loop detector

Written by Claude, 17 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of 11D supergravity.

## Read first
- `../TWO-LOOP-STAGE1.md`, `../gateA/GATE-A.md` and especially `../gateA/GATE-A2.md` (in I8-workspace/work/two-loop/).
- Public release `I8/` (read-only): 1-papers/I8-order-three-paper.pdf; 2-evidence/CLAIMS.yaml; 2-evidence/order-three-code.
- Earlier lower-arity work on the order-three source, in 2-evidence/provenance/collab/: STATUS.md, HYPOTHESES.md (in particular "Ward-comparison", C1, D, F, G1/G2, and the "six-point checklist"), handoffs/20261115T115715Z through 20261115T170622Z (the six-field "GX" certificate, seven-field strata coverage, rank-five pairings). Older notes cited there may be in the original Codex workspace `I8-allorder` on this machine, if you have access to it.

## Where things stand
Gate A2 shows that the ten-point functional Λ∘ℜ is a valid necessary test for two-loop cancellation **if** the classical obstruction 𝒪 = (S_1, S_2) is removable through total BV valence ten, i.e. χ₉ := π₁₀[𝒪] = 0 in H¹(C_{≤10}, s₀). In that case cancellation requires
  q₂ = (π⁶ℓ_P¹⁸/442368) · Λ(P_unit).
Deciding the full χ₉ means a large rank problem (rank M₉ = rank[M₉ | o₉]).

## Goal: decide a restricted version that suffices for the detector
**X1. Minimal restoration.** Determine exactly which lower-arity identities the detector's descent argument uses: which multiplicities, which Ward identities, which sectors (extremal symbols at seven and nine legs, soft jets, positivity). Formulate the smallest condition χ₉^restr such that χ₉^restr = 0 suffices for the Gate A2 conditional proof. Prove that it suffices.
**X2. Ward-module route.** Decide χ₉^restr using the project's Ward-module machinery: the polynomial rigid Ward cohomology of amplitudes, its support on totally isotropic momenta, and the extremal reduction. The earlier work already treated the order-three source at six fields (GX certificate) and seven fields (rank ≥ 2 strata; collinear and soft stalks open). Complete what χ₉^restr needs: the remaining seven-field stalks, and eight and nine fields in the relevant sectors.
**X3. Comparison.** State and prove, or isolate precisely, the comparison between this Ward-module vanishing and the local BV statement χ₉^restr = 0. This is the earlier "Ward-comparison" proposition, which was conditional; HYPOTHESES.md gives its scope.
**X4. Outcome.** Exactly one of:
- (a) χ₉^restr = 0, proved with certificates, so the cancellation equation is a valid test;
- (b) χ₉^restr ≠ 0, with an explicit witness, so the classical obstruction is already visible below ten particles. This does not refute the classical theorem, but report it at once;
- (c) a precise mathematical obstruction to (a) or (b), with a size estimate for the remaining computation.

## Rules
- Deliverable: chi9/CHI9.md (verdict paragraph first), with certificates and replay in chi9/.
- Handoffs in chi9/handoffs/ every 2 hours, each with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- Public I8/ read-only. Exact arithmetic (multi-prime only with justified bounds). No loop integrals. No helper agents. Stop at once if you find an error in the audited classical theorem.
