# FINDING-017: the CPY value α = ℓ₁₁⁶/384 is quoted without CPY's convention for ℓ₁₁

**Severity:** minor (external input, never evidence; but a reader comparing with the literature needs the convention).

**Location.** Note §3.1 (`src/sec-target.tex` l. 8) and §7.2 item 1 (`sec-scope.tex` l. 9); CLAIMS `T2-S3-target`, `open-S3-physical-reading`.

**Evidence (checked against the source, S3 auditor).** Chester–Pufu–Yin, arXiv:1804.00949, eqs. (1.1)–(1.3): A = f(s,t)·A_SG,tree with f = 1 + ℓ₁₁⁶ f_{R⁴} + …, f_{R⁴} = stu/(3·2⁷) — so 1/384 is right — **in the convention 2κ₁₁² = (2π)⁵ ℓ₁₁⁹** (their scattering normalization; they note the ABJM literature's Polchinski convention 2κ₁₁² = (2π)⁸ ℓ_p⁹, ℓ_p = ℓ₁₁(2π)^(−1/3)). In another convention the number 384 changes. The workspace (TWISTED-STATUS §3.3) cites CPY eqs. (1.1)–(1.3) through Gate A2 §9 eq. (17).

**Suggested fix.** "… the Chester–Pufu–Yin value α = ℓ₁₁⁶/384 (their eqs. (1.1)–(1.3), with 2κ₁₁² = (2π)⁵ℓ₁₁⁹; used through Gate A2 of the two-loop release) …".
