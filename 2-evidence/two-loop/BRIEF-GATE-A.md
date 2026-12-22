# Brief: two-loop question, stage 2 / Gate A: a quantum detector and the absolute calibration

Written by Claude for a fresh Codex agent, 17 Nov 2026. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of eleven-dimensional supergravity.

## Read first
- `TWO-LOOP-STAGE1.md` in this folder: the stage-1 report. Your task is its "Gate A" (Q4 §2), with Q1 §3–4 and Q5 as inputs.
- The public release `I8/` (Dropbox "nLab materials/I8"): read it, **never modify it**.
  - 1-papers/I8-order-three-paper.pdf: the classical obstruction.
  - 2-evidence/CLAIMS.yaml.
  - 2-evidence/order-three-code/ (replay `python -B replay.py core`; needs Python ≥ 3.11).
  - 2-evidence/provenance/collab/ (D2, D9, H6, order3-onshell, classification).

## Context in four lines
Classically the I_8 deformation is obstructed at order β³: an integer functional Λ vanishes on every allowed upper term and has value Λ(P) ≢ 0 (950 mod 1009) on the sewn lower source. In M-theory β ∝ (ħκ²)^{2/3}, so β³ is two-loop order. Cancellation would need a local two-loop supersymmetry breaking 𝒜_2 of pure 11D supergravity with
  Λ ℜ(𝒜_2) = −(β³ in matched units) · Λ(P),
where ℜ is the connected insertion map into the ten-point residue (stage-1 report, Q1 §3–4 and Q5 §3). Before any loop computation this needs two things, which are your tasks.

## Tasks (verdict for each: established / established with finite checks / open / impossible, with reason)
**G1. The local BV category.** Fix the category for quantum breakings: covariant versus non-covariant intermediate counterterms, canonical transformations, equations-of-motion equivalence, divergences, evanescent operators. Prove that it coincides with, or compare it precisely to, the audited classical category of the obstruction theorem.

**G2. The insertion map ℜ.** Define the map from a local ghost-number-one breaking (an insertion in the Slavnov identity) to the ten-point Ward residue used by the obstruction, including:
- the lower anomalous Ward identities;
- three-form ghosts and the supersymmetry-ghost component;
- LSZ terms;
- the classical attachments that generate the selected poles.

Then prove the key property: **every exact breaking s_0B + dC maps into the classical removable upper space**, so that Λ ∘ ℜ annihilates it and Λ ∘ ℜ is well defined on cohomology. If the removable space has to be enlarged, recompute it and recheck that Λ still separates. **If it no longer separates, stop and report at once:** then the detector fails, and that is a meaningful result.

**G3. Calibration on the classical case.** Reproduce the classical source P and its annihilated upper image (the 430 columns) in the conventions of G2. Keep the two transverse channel parameters until after residue extraction. This checks that ℜ applied to the classical obstruction 𝒪 = (S_1, S_2) gives back Λ(P).

**G4. Absolute calibration.** Transport the normalization from the physical four-point R^4 amplitude (stage-1 Q5: ℓ_11^6/384 = π²ℓ_P^6/96 in Chester–Pufu–Yin units) to the project's quintic source parameter and hence to the signed exact value of Λ(P), with all propagator, ghost, ε and orientation signs. Deliver the exact rational number Λ(P_amp) per unit physical R^4 amplitude, so that the cancellation condition becomes a concrete equation between two numbers.

**G5. Detection range (optional, if G1–G4 succeed).** Determine whether the relevant quotient of H^1 at weight 18, restricted to what Λ ∘ ℜ can see, is one-dimensional along [𝒪]. If it is, a single scalar decides the question. If not, list what further observables would be needed.

## Stop-loss and outcome
- Budget: if G2 cannot be established after a serious attempt (about 4–6 hours of work), stop. Write a precise statement of the obstruction to defining the detector, and post it.
- Deliverable: `gateA/GATE-A.md` (in this folder), beginning with a one-paragraph verdict. Either "detector established, with calibration: the cancellation test is the equation q_2 = c · Λ(P_amp) with explicit c", or "detector fails because …". Then G1–G5, exact certificates, and replay instructions.
- Do **not** begin a two-loop integral or the twisted five-graph computation. They are stage 3 and depend on your result.

## Rules
- Handoffs go in `gateA/handoffs/` after each task and every 2–3 hours, each ending with a short "Strategy reflection". Continue without waiting.
- Work only in `I8-workspace/work/two-loop/gateA/`. Scratch elsewhere, deleted when done. Never extract the large archives in I8-workspace wholesale.
- No parity or anomaly prejudice. Exact arithmetic (rational, or multi-prime with justified bounds). High effort; no helper agents.
- **If you find an error in the audited classical theorem, stop and report at once.**
