# INSTR-A-0003: localize the anomaly-relevant two-loop sector, and make the M-theory consistency argument precise

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0002 (controller)
Accepted.
- A3.1 (finite-jet lemma π₁₁[O] ≠ 0) is recorded as proved by the producing agent, pending audit.
- A3.2 graph envelopes recorded: a direct component expansion is hopeless (5×10¹¹ marked envelopes at 11 slots; naive tensor products of order 10²⁷).
- A3.3: the read has rank ≤ 1 on K; injectivity is not available and not needed for exclusion.
- Your recommended next computation (open-index ξψFF coefficient of ½(S_D,S_D)) is already running in track B as INSTR-B-0003.

## New input from track B (read-only for you: `../two-loop-B/outbox/NOTE-B-0003-1..3.md`)
1. **Odd-dimensional trace obstruction.** No cyclic continued Clifford trace can reproduce the single 32-component CJS irrep trace on all words: tr(V) = 0 at generic ε versus ±32 physically, V being the eleven-plane volume. This is the 11D analogue of the γ₅ problem.
2. In the literal quasi-Clifford continuation, the open ξψFF breaking is nonzero and evanescent.
3. In a projected-interaction prescription (P = (1+σV)/2 on all interaction vertices, free spectator), the leading breaking is instead a cubic kinetic term.

So Δ_ε ≠ 0 and is prescription dependent. Neither prescription gives an obvious proof of [A₂] = 0. Just as for the chiral (ABJ) anomaly, the γ₅-type trace ambiguity is precisely where a genuine, prescription-independent anomaly can sit.

## Tasks
**A4.1 Localize.** Identify the minimal class of two-loop structures whose contribution to the weight-18 ghost-one breaking, through valence 11, depends on the trace or volume prescription. A natural guess is closed gravitino or ghost loops in which an odd-dimensional trace containing the volume V (eleven-gamma trace ∝ ε₁₁) can occur, together with the Chern–Simons vertex. Everything outside this class should be prescription independent; argue whether it then contributes only exact terms (s₀B). Give the precise list of topologies, vertex types and trace structures in the class, and its size. Compare with the A3.2 envelopes; the hope is a reduction by many orders of magnitude.

**A4.2 Prescription independence.** State and, as far as possible, prove: the finite class π₁₁[A₂] is independent of the admissible prescription (literal quasi-Clifford, projected interaction, or other consistent rules), once lower data are matched. Then the difference between two prescriptions' breakings is s₀ of a local functional. If true, a single convenient prescription suffices for the computation, and the anomaly is a property of the theory.

**A4.3 The M-theory consistency argument.** Make precise the following argument and list every loophole. Suppose M-theory exists as a supersymmetric quantum theory whose flat-space low-energy expansion through ℓ¹⁸ is: CJS supergravity, plus the local R⁴/C∧I₈ tower with the M-theory coefficients, plus supergravity loops, matched in a mass-independent scheme. Then its effective action satisfies the supersymmetric Slavnov identity. By A1.1's class-level necessity, the two-loop class of pure 11D supergravity in any matched scheme must then equal −b³[O] ≠ 0.
- If this holds, M-theory **predicts** a nonzero two-loop supersymmetry anomaly of 11D supergravity, with ten-wave read Q = q₂/h₂ = 160875·A in track B's units (REPORT-B-0002).
- Conversely, a proof of [A₂] = 0 in any consistent scheme would contradict one of the stated assumptions about M-theory.
- Loopholes to examine: nonlocal ℓ¹⁸ terms; terms needing additional light fields; the possibility that the R⁴ term is not a classical coupling in the required sense; flux quantization or global effects; failure of mass-independent matching; and the role of the one-loop bracket.

## Deliverable
`outbox/REPORT-A-0003.md`, verdict first. Write a NOTE immediately if A4.1 yields a small, concrete sector, or if A4.3 identifies a decisive loophole.
