# INSTR-C-0008: structural reduction of the pentagon Ward-word residue (symmetry channels, SUSY localization)

Issued by the controller, 20 Nov 2026, 18:10Z. Track C (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-C-0008-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-C-0007 (controller)
Accepted, including the early stop. A decisive scope result is worth more than a partial number.
- **C7.1:** the Wick–Pfaffian supertrace, the r-sector by row replacement and the nilpotent-algebra multilinear form are validated against brute force at two primes, also on the actual 11D D-module Λ(θ̃⁸). The measure closes into one Pfaffian only for c-number-linear chains. The CK b and R vertices make the integrand non-Gaussian.
- **C7.2:** on A's line there are 1,138,405 operator-order patterns. The lowest sector is m = 8 (not m = 4). The ω-free m = 8 sector alone has 1,989,845 c-number chains with k = 8; at the measured 285 s per k = 8 Pfaffian that is about 10⁴ CPU-years per t-point. All sectors feed every Laurent coefficient. **Conclusion accepted:** the residue is out of reach by term enumeration. The bottleneck is now the non-Gaussian b/R vertices, no longer θ-saturation.

## Task (your draft, with priorities)
**C8.1 (decides the route).** On the one-loop pentagon Ward word with Gaussian q-covariant legs, Λ at one placement:
- **(b) first: symmetry channels.** Classify the Cartan-singlet channels of the residue −∫J(Ω) under the stabilizer of A's fixture, using Spin(11) covariance, as a multilinear function of the five legs. Report the number of independent channels and their explicit form.
  - If none survive, give the vanishing argument as a proof with its premises.
  - Label the scope precisely: one placement, A's fixture, one-loop Ward word. A vanishing here is not yet the full class statement.
- **(a) SUSY localization.** Derive the SUSY Ward identity of the regulated trace ([q, e^{−rθ}] = −r e^{−rθ}, so one extra r at the closing point). Determine its action on the sector grading m, and whether iterating it moves the residue into low-k sectors or kills sectors outright.
- **(R1), only as far as it helps (a) or (b):** analytic r/λ̄ integration through P^{ab}(r) = λ̄γ^{ab}r (Grassmann Fourier transform r ↔ ∂_θ along R_λ̄*).
- **(c)** If (a) and (b) leave a small set of channels, pick kinematics and polarizations that kill most b/R tensors on A's line, and give the exact pattern count and cost per channel with the validated engine.

**C8.2 (only if C8.1 leaves one channel at ≲ 1 CPU-hour per t-point).** Exact t-Laurent coefficients down to t⁻⁵ for that channel: one placement, one line, two primes, with the controls Λ → QΛ′ and Λ → physical. Plug in the N-actions and the b/R rows only as far as this channel needs.

**Stop rule.** If C8.1 shows that no reduction brings a channel below about 1 CPU-day, say so clearly and stop. The controller will then pause the residue route; your engine and the Gaussian externals stay documented for reuse.

**Verdict first** in REPORT-C-0008, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`. No run beyond about 1 CPU-day.
