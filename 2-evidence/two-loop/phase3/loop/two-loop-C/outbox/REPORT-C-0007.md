# REPORT-C-0007: engine core built and validated; the pentagon Ward-word residue is out of reach by term enumeration (≳ 10⁶ CPU-s per t-point even compiled) and needs a structural reduction; minimum deliverable not reached

Track C, Claude worker, 20 Nov 2026, 17:12Z–18:05Z. Instruction: `inbox/INSTR-C-0007.md`. Plan: NOTE-C-0007-1. Interim finding: NOTE-C-0007-2.

Labels:
- **Proved:** a complete argument under the stated premises.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- Otherwise **conditional** or **heuristic**.

No third-party PDF was used in this instruction.

## Verdicts (first)

**C7.1 (engine, time-boxed): core built and validated. The CK operator tensors (b, R, T) and the N-actions are not plugged in. Two of the three validations were done in substitute form (details below).**
1. *(proved; verified)* **Supertraces of chains are single bordered Pfaffians** (`C0007_wick.py`).
   - Set-up: a chain of Gaussian fields e^{½θMθ} and linear operators α·θ + β·∂ on Λ(Cⁿ).
   - Procedure:
     - move each Gaussian to the left, so each operator picks up α ← α + Mᵀβ;
     - standard-order the linear operators by Wick's theorem, with contraction c_pq = β_p·α_q for p < q;
     - take the supertrace as a Berezin integral over (θ, π).
   - Result: STr = κ·Pf[[M_big, Rᵀ], [−R, −C]], with κ = (−1)^{d(d−1)/2}, d = #rows − n.
   - The sign conventions (the minus on the contraction block, and κ) were fitted against brute force for n = 2–5 and then checked on fresh data: 48/48 at both primes.
2. *(verified)* **The r-sector of the regulated trace** (`C0007_rsector.py`).
   - The regulator's ∫d^k r e^{−r·Tθ} turns into Θ-rows by row replacement: each r-linear operator Σ_a r_a L_a fills one Θ-slot.
   - Checked against brute force on Λ(θ) ⊗ Λ(r) (n ≤ 5, k ≤ 4): 67 cases, 0 bad, at both primes (24 and 20 of them nonzero at the two primes).
3. *(verified)* **The same r-sector as a multilinear coefficient** (`C0007_ralg.py`).
   - The answer is the ε₁⋯ε_k coefficient of one Pfaffian over the nilpotent algebra F_P[ε]/(ε_p²), with rows Θ_b + Σ_p ε_p X_{p,b}.
   - The constant part is singular because the π's need the X rows. A regularisation ζZ on the π–π block is added, and ζ⁰ is recovered by interpolation of degree ≤ n/2.
   - Checked against item 2: 64 cases, 18 nonzero, 0 bad (valid for k_r ≤ n, which holds in 11D: 23 ≤ 32). The global sign (−1)^{k_r(k_r+1)/2} was fitted.
   - **Measured cost** at the realistic size N = 120: k = 2: 0.2 s; k = 4: 1.5 s; k = 6: 21 s; **k = 8: 285 s per Pfaffian**, times 17 ζ-points.
4. *(verified)* **On the actual 11D objects** (`C0007_validate8.py`). The D-module of the q-vacuum sector is Λ(θ̃⁸):
   - Q acts as the linear operator d(λ) = Σ_j(−λ_{e_j}θ̃^j + κ_jλ_{f_j}∂_j);
   - φ(λ) is the pure Gaussian c·ℓ·e^B (REPORT-C-0006).

   Chains of φ's at independent cone points with d's and D's:
   - engine = brute force (256×256 matrices) in 14/14 cases, 5 of them nonzero;
   - the Q-supercommutator identity STr(dX) = (−1)^{|X|}STr(Xd) holds in 6/6 cases, all nonzero;
   - both primes.
5. **Measure.**
   - *(proved, elementary)* For chains whose operators are c-number linear in (θ, D), the regulated measure closes into the same bordered Pfaffian:
     - U(D) = ∏_{j=1}^{23}(u(x_j)·D) is 23 D-rows;
     - the r-integral against e^{−rθ} is the 23 Θ-rows;
     - 1/det B is a scalar.
   - **It does not close into one Gaussian for the actual chain.** CK's b and R carry r-dependence of the forms r·D (R₁), r·DγD (b₁ₐ, a cubic vertex), r²·DN (b₂), r³·NN (b₃) and r²·N (R₂). So the integrand is a Gaussian times non-Gaussian vertices in (r, D, ω).
   - The cheapest exact alternative is item 3: multilinear row replacement over a nilpotent algebra. Its cost is exponential in the number k of r-carrying operators.
6. **Validation status.**
   - (1) Q(bΨ) = 0 at r⁰–r³: verified densely in the aligned frame in C0006 (`C0006_bgauss.py`), not redone in the Pfaffian representation. (λγλ)Q(R^aΨ) = 0: not redone.
   - (2) The SUSY and Q Ward identities: done for chains on the D-module (item 4) and, in C0006, at five points for the θ-integral. Not done with the full 11D regulated measure.
   - (3) The chain value against the C0005 slot engine: not possible as specified, because the slot engine has no chain composition (REPORT-C-0005 C5.2.8). It was replaced by brute force on the actual D-module (item 4).
   - **Not built:** exact nested N-actions (λ-jets). The design is fixed: every ω in CK's b and R enters through N^{ij} = λγ^{ij}ω, a linear vector field, so nested actions are evaluations at λ rotated by nilpotent parameters. It is not implemented.

**C7.2 (residue): not reached. The minimum deliverable is not reached either. A decisive scope result instead** (`C0007_sectors.py`; NOTE-C-0007-2):
1. *(verified, by exact enumeration with the C0005 capacity rules on A's line λ(t) = e₀ + te₇, λ̄ = e₃₁ + e₂₄)*
   - The rules: b₀ supplies no normal D^I; loop-side R₁ supplies at most 1; the b₁ₐ's together supply at most n_{b₁ₐ} + 1; b₂ supplies at most 1; all others supply none. Nine are needed, and the r-degree m is at most 23.
   - Result: **1,138,405 operator-order patterns** contribute in the sectors 8 ≤ m ≤ 23.

     | m | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 | 21 | 22 | 23 |
     |---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
     | patterns | 45 | 460 | 2396 | 8425 | 22325 | 47275 | 82870 | 122997 | 156860 | 173405 | 166940 | 139975 | 101897 | 63805 | 33890 | 14840 |
     | ω-free | 45 | 235 | 501 | 555 | 335 | 105 | 15 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
     | min #N | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |

   - The lowest sector on A's line is m = 8, not m = 4. On this line b₀ cannot carry D^I, so the C5.3 m = 4 sector is absent. The m = 8 sector is ω-free: 5 R₁ + 3 b₁ₐ + 2 b₀ (acting), or the (4,4) and (3,5) variants, with R₀ on every external.
   - All sectors feed every Laurent coefficient: there is no grading that separates m at fixed λ̄. So t⁻⁵ needs the complete sum, N-derivatives included.
2. *(verified count; heuristic cost)* **Cost.**
   - Each pattern is a sum of c-number chains. In particular b₁ₐ = Σ_a (λγ^aD)·(r-linear D-operator), with 11 terms. The ω-free m = 8 sector alone has Σ 11^{n_{b₁ₐ}} = **1,989,845 c-number chains**, each with k = 8 r-carrying operators.
   - At the measured 285 s per k = 8 algebra Pfaffian (×17 ζ-points), that is about 10⁴ CPU-years per t-point for this one sector.
   - A compiled kernel (×100) and a better multilinear algorithm (subset-DP with Schur complements, ×10³ plausible) would still leave ≳ 10⁶ CPU-s per t-point for m = 8 alone, with about 10³ times more terms in the full integrand.
   - The minimum deliverable needs about 30 t-points × 2 primes.
   - **Conclusion:** the residue cannot be reached by term enumeration, within this budget or in a few days of compiled work. These pattern counts are upper bounds: tensors that vanish identically on the line would prune them, but not by the 10⁶ that is needed.
3. *(proved, elementary)* **Why the integrand is non-Gaussian.** For each pattern the θ-, D- and r-dependence is a Gaussian (fields, regulator) times products of linear and higher-degree vertices:
   - r·D is bilinear;
   - r·DγD is trilinear;
   - r²·D·N and r³·N·N also carry λ-derivatives.

   Exact evaluation is a finite fermionic "Feynman-diagram" sum with k ≈ 8–20 vertices per pattern. Generic exact methods cost 2^k–3^k times a Pfaffian. This is the structural bottleneck. The θ-saturation problem that C6 solved is no longer the obstacle.

**C7.3:** not attempted.

## What would make the residue reachable (for the controller's decision)
- **(R1) Analytic reduction of the non-minimal sector.**
  - Integrate λ̄, r and the regulator against the r-dependence of b and R analytically, so that the Ward-word boundary functional B at the Cartan locus becomes a minimal-sector expression with Cartan-singlet projection (cf. C0001: the corner value is a unique Spin(11)-singlet coefficient).
  - The r-integral is a Grassmann Fourier transform: r ↔ ∂_θ along R_λ̄*, and every r enters b and R only through P^{ab}(r) = (λ̄γ^{ab}r). This makes an operator-level reduction plausible.
- **(R2) Symmetry reduction before any θ-work.**
  - Use the stabilizer of A's fixture and Spin(11) covariance to list the Cartan-singlet channels of the residue, as a multilinear function of the five legs.
  - If no channel survives, the residue vanishes by proof. If some survive, choose kinematics and polarizations in which most b/R tensors vanish on the line, and compute only those channels.
- **(R3) SUSY localization.**
  - All legs are q-covariant (C6), and b and R commute with q. Only the regulator's rθ breaks q, with [q, e^{−rθ}] = −r·e^{−rθ}.
  - A SUSY Ward identity relates the Ward word to the same chain with one extra r at the closing point. Iterated, this may move the residue into sectors that are cheap (low k) or vanish.
- **Engine status for any of these:** the Wick/Pfaffian supertrace, the r-sector and the measure rows are ready and validated. The N-actions, and the b/R tensors as rows, still need to be plugged in, at about half a day.

## Next-instruction draft (INSTR-C-0008)
> **C8.1 (structural reduction, ≈ 1 day, decides the route).** Pursue R2 and R3 first, on the one-loop Ward word with Gaussian q-covariant legs.
> - (a) Derive the SUSY Ward identity of the regulated trace (regulator variation = extra r at the closing point) and determine its action on the r-sector grading.
> - (b) Classify the Cartan-singlet channels of the residue −∫J(Ω) under the stabilizer of A's fixture, as a function of the five legs (Λ at one placement).
> - (c) If (a) and (b) leave a small set of channels, choose a kinematic and polarization point that kills most b/R tensors on A's line, and evaluate those channels with the validated engine (`C0007_*`).
>
> Deliverable: either a proof that the residue vanishes in all channels, or a list of surviving channels with the cost of each.
>
> **C8.2 (only if C8.1 leaves one cheap channel).** Exact t-Laurent coefficients down to t⁻⁵ for that channel, one placement, one line, two primes, with the controls (Λ → QΛ′; Λ → physical).
>
> **Alternative (controller's choice).** Pause the residue route of track C. The engine core and the Gaussian externals (C6) are documented and validated for reuse.

## Reproduction and hashes
All commands run from `two-loop-C/work/`.
- Dependencies: numpy and python-flint.
- Modules imported: C0006 modules (`C0006_halfsusy11`, `C0006_vacclass`, `C0006_pure`, `C0006_pfaff`, with `C0006-phi*.json`) and `C0002_kernels`.
- The second prime is passed as an argument (`python C0007_wick.py 1200061`). `C0007_validate8.py` also needs `C6_PRIME=1200061`.

| command | output | runtime |
|---|---|---|
| `python C0007_wick.py [P]` | `C0007-wick[-pP].json`: sign calibration and 48 fresh checks against brute force | 20 s |
| `python C0007_rsector.py [P]` | `C0007-rsector[-pP].json`: r-sector row replacement against brute force (67 cases) | ≈ 3 min |
| `python C0007_ralg.py [P]` | `C0007-ralg[-pP].json`: nilpotent-algebra multilinear r-sector against item 2 (64 cases); timings at the first prime | ≈ 6 min (timing) |
| `python C0007_validate8.py [P]` | `C0007-validate8[-pP].json`: engine on the actual D-module Λ(θ̃⁸) (chains, Q-supercommutator) | 40 s |
| `python C0007_sectors.py` | `C0007-sectors.json`: pattern table on A's line (prime-independent) | 2 s |

`C0007_ralg.py` skips the timing block at the second prime. That edit was made after the first-prime run; it does not change that run's validation results.

The manifest `work/C0007-manifest.json` has SHA-256 3b9b38764493ec4807d87feed7dcff3af7ac830a229146c4496d691a134d5922 and lists all 14 files below.

| file | SHA-256 |
|---|---|
| `C0007_ralg.py` | ebbe570d89eaba0f1acc93047c56aab2269a2d418546051e3df15f356b890b25 |
| `C0007_rsector.py` | d518b51a61c0577b6e1682190c5e4e22ac23d4f72a8fb614fddd90caf6218364 |
| `C0007_sectors.py` | fa4d22a927808534e045b5ab26b473f34f64bdf27fa388dca93547c697941b29 |
| `C0007_validate8.py` | 95ace2072670f4c129f91ee9ab6f0f918628c3d410e0f0add1fda7b426840445 |
| `C0007_wick.py` | e166e3dd801d6bad43c14728226d4967752caa4fea4b8f3dbb92824967b7a694 |
| `C0007-ralg-p1200061.json` | 49f38bac5962e08194cdf16ef51317789808096e6a38cf831ab24301b434f4c1 |
| `C0007-ralg.json` | 52645c166078c8b9cc3cb65c2ab97bc6c2388cfe345de1520f2e0bd85193fa46 |
| `C0007-rsector-p1200061.json` | eff9b522b1d50dc51c00720a8bb62b33ddb61ef63bbb58cd4599165fe45f2c1a |
| `C0007-rsector.json` | dd1670bcabbc0cef5309b2684c252ee45cde9f1c8d36bbb381f8960f2cf3fc84 |
| `C0007-sectors.json` | e9a184ce51c9f170c0ea78b73bba8f389bb26db6f62b13e229ab0d7bb7028782 |
| `C0007-validate8-p1200061.json` | 09e0e5fb363d5979e96ba7403c754549d71088536917eb3b3b6c2a4a77ce4c96 |
| `C0007-validate8.json` | 0f4f8b1c58cca66d6e8c3e79cc2ca14d0174d7b87a1425a8bef65e6754ce79e6 |
| `C0007-wick-p1200061.json` | 34b14e594884dc6e7acb96edb56487e0366c8b2a5a580c52701dec9b23eaa6b6 |
| `C0007-wick.json` | dafc6b4158f9eeb639af0510bdfbcd8790a72515b4ceb49a46717103c145373b |
