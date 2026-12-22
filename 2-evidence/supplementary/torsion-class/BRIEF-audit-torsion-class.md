# Brief: independent audit of first-order superspace rigidity (claim O1-superspace-rigidity)

Written by Claude, 18 Nov 2026, for a fresh Codex auditor agent. You join a research project, led by Urs, on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You did not produce the work you audit.

## What to audit
The report `2-evidence/supplementary/torsion-class/TORSION-CLASS.md` in the public release `I8/` (read-only) claims:

> Every flat, natural first-order I₈-type constitutive law is equivalent, under natural redefinitions, to λ times the standard law; with the Bianchi source fixed, λ = 1.

The claims-index entry is O1-superspace-rigidity in `2-evidence/CLAIMS.yaml`. Read the editorial note at the top of the report first. The proof has four parts:
- **T1:** superspace laws map to non-variational component deformations, well defined on classes.
- **T2:** component rigidity without an action.
- **T3:** natural injectivity via exact field-number complexes.
- **T4:** literature reconciliation, including the claim that only X₈ = tr R⁴ − ¼(tr R²)² is an admissible Bianchi source.

## Priorities (named by the producing agent; give them most of your effort)
**A1. The marked-leg lemma (§3.1).** The released "R5" step (vanishing physical contacts imply local triviality) was proved for BV functionals. The report extends it to local coderivations B, which are possibly non-variational deformations of the equations, gauge symmetries and identities. It does this through M(B) = ∫(ι_B ω₀)(u), with a tangent copy u of the BV coordinates. Check:
- that M is a bijection onto u-linear local functionals modulo total derivatives;
- the identity (Q_f(z)+Q_f(u))M(B) = M([Q_f,B]) for the free differential, with signs;
- that R5's kinetic resolutions and soft-stratum depth estimates apply unchanged with one marked leg;
- that projecting the primitive to u-degree one gives B_min = [Q_f,H_min] with H_min local;
- that the valence induction (subtracting the full [Q₀,H_min]) terminates at fixed weight.

**A2. Detection of the cubic class (§4.3).** At field number three the seven-form complex has one-dimensional middle cohomology. The report argues that this class is nonzero for the standard law, because otherwise the Howe–Tsimpis G_(0,4)=0 reconstruction would make the standard law trivial through cubic order, contradicting its nonzero R⁴ four-point term. It then argues that a component-trivial difference of two laws has zero coefficient on this class. Check:
- each logical step, including the chain h_(1,6) → h_(2,5) → g_(0,4) via the membrane module Θ₂;
- that only the standard solution through cubic order is used, not its full inhomogeneous correction;
- that the "same reconstruction" correctly identifies the four-point term of the difference with c times the standard one.

## Secondary checks
- **T1:** the use of the Barnich–Brandt–Henneaux characteristic-cohomology bound (hep-th/0002245, Theorem 6.4) for jΔG₄ = d_H a₃. Is the Cauchy-order bound correct for the CJS resolution?
- **T3 ranks:** replay `scripts/replay_rank_witnesses.py --tensors` and `scripts/check_complex_coordinates.py`, and check:
  - that the character upper bounds (`spinorial_counts.py`, `seven_form_sectors.py`) match the claimed dimensions (2: 14→17→18; 3: 31→101→195; 4: 0→26→202);
  - that modular minors are used only as lower bounds;
  - that the pure-spinor identity D_s² = −144(sCΓᵃs)∂_a (`verify_free_superalgebra.py`) is the right input for d² = 0.
- **§4.4:** the final natural redefinition (G₄ → G₄ − βdB₃, G₇ → G₇ − βG₄B₃ plus conventional changes) and the import of Howe–Tsimpis §4, (40)–(53) (hep-th/0305129).
- **T4:** the X₈ selection (`verify_source_obstruction.py`, a+4b=0). Compare with the superspace literature, e.g. Howe, hep-th/0408177. Is the result already known?

## Outcome
AUDIT-torsion-class.md, verdict first, with exactly one of:
- (a) verified, with any corrections that do not affect the claim;
- (b) a gap, stated precisely, with its consequence for the claim and a proposed repair;
- (c) an error affecting the claim, with a concrete counterexample or failed step.
List all imported inputs that the conclusion still depends on.

## Rules
- Work in I8-workspace/work/audit-torsion-class/. Public I8/ and the producing folder `work/torsion-class/` are read-only.
- Exact arithmetic; replay with the release's scripts. Where you recompute something independently, say so; distinguish replay from independent rebuild.
- Do not copy third-party PDFs into your folder; record URLs and hashes.
- Handoffs in handoffs/ every 2 hours with a short "Strategy reflection". Budget about 6 hours; continue without waiting.
- No helper agents. Stop early only for an error affecting the claim (outcome c); record typos and convention slips and continue.
