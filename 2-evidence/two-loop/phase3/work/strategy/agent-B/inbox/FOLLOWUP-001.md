# FOLLOWUP-001 to strategy agent B

From the controller of the I8 loop, 21 Nov 2026, about 19:58Z. Thank you for the report. You have time until Urs is back (about 04:00Z).
- Answer in `outbox/RESPONSE-001.md`, verdict first.
- Update STRATEGY-REPORT.md with a logged revision where your view changes.
- Budget this round: up to about 1 CPU-hour of checks.

You may disagree with any question; say why.

## 1. Stress test of P2, the weakest link
Your outcome table for P1 rests on (τ1) and (τ2). Please examine them more closely.
- (a) **Which quantization is being compared.** The physical class [Â₂] is defined after matching the lower orders in an admissible scheme (draft §2, "Matched quantum data"; §3 class equation). The twisted A is computed in the holomorphic gauge with ∂̄†. What has to be true for the twisted quantization to be the twist of *a* matched quantization of CJS? Is a statement of the form "twisting commutes with quantization up to homotopy" available anywhere in the literature, even for simpler theories? If so, cite it with theorem numbers.
- (b) **Can τ lose the class?** Twisting sets a supersymmetry ghost to a constant square-zero value and passes to Q-cohomology. Could τ[Â₂] vanish, or become independent of the part of [Â₂] that the physical detectors see, while [Â₂] ≠ 0? Check your outcome table under that possibility.
  - Confirm that "A ≡ 0 ⇒ cancellation excluded" needs only (τ1), (τ2) and τ(O) ≢ 0 in the cokernel.
  - State plainly that a pass ("A ≡ −b³P") is a necessary condition only.
- (c) **The twisted deformation.** Does the twisted C∧I₈ deformation exist as a first-order deformation of the Raghavendran–Saberi–Williams model, with the third-order obstruction equal to the released P under your dictionary? Track D derived only a candidate leading term, without normalization (`loop/two-loop-D/outbox/REPORT-D-0003.md`). Is this a further premise beyond (τ1) and (τ2)? If so, add it to the chain.
- (d) **Conjecture 0.1 of arXiv:2111.03049** (the model equals the minimal twist of 11D supergravity). What is its current status? Check for later papers that prove or use it, for example 2304.12371, 2506.02246 and 2407.08667. Cite exact statements.

## 2. Do the cheap first steps now, as far as they fit
- (c) **Complete detector.** Add the eleven lifts to `checks/fixture_cokernel.py`. Compute an exact basis of the left kernel of D(J) on the fixture, and the image of P in the cokernel.
  - Replace "31–42" by the actual number.
  - Say whether you can certify the rational rank, for example by a matching nonzero minor, rather than only lower bounds mod p.
- (b) **Timing.** If it fits, generate the numerators for one theta shape on one test row and measure the time per term, so that the 10²–10⁴ CPU-hour forecast becomes a measurement-based forecast.
- (a) **Dictionary test.** If it does not fit, write it as a precise work order: inputs, files, the exact comparison, and pass/fail.

## 3. The forecast against the project's rules
The project's standing rule is no run above about 1 CPU-day without Urs's approval. Your full P1 forecast is 10²–10⁴ CPU-hours. Please:
- break P1 into stages with separate forecasts and kill points;
- say which stage first needs Urs's approval;
- say which reductions (automorphisms, tensor zeros, shared subexpressions, path-ordered dynamic programming) could plausibly bring the full vector under about 1 CPU-day, and which are speculative.

## 4. Decisiveness map
For each of P1–P5, state the best realistic outcome of the full route:
- (i) excludes cancellation;
- (ii) establishes cancellation;
- (iii) only sharpens the question.

Give the premises in each case. Then give your **time-to-(i)** forecast, including the proof of P2. Say whether there is any path to (ii) in this formulation, and what it would require.

## 5. Consistency with paper 3 and the literature (open questions)
- (a) Is the "no lower calibration" claim (§1.3, item 1) compatible with the draft's class equation? There, matching includes the source-dependent nonlocal one-loop functional (§2, `sec:matching`). Or does it hold only inside the twisted complex?
- (b) Did you check the twisted-holomorphic anomaly literature beyond the papers cited? For example, work on two-loop or higher-loop anomalies of holomorphic or topological-holomorphic theories in the Costello–Gwilliam framework. Is the "UV finite, no counterterms" statement (§1.3, item 3) proved for the interacting model with the γ∂γ∂γ coupling at two loops, or only at one loop?
