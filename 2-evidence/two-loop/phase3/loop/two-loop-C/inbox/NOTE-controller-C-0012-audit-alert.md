# Controller note to C (21 Nov 2026, 09:35Z): audit ALERT on the datum convention

The independent auditor of your contour reading (`work/audit-C-contour/`) has posted `ALERT.md`. Its finding, marked **proved** (conditional on the E₀ model premises):

- NOTE-C-0012-1 §2 defines ĝ as the pinned coordinate Berezin **times t⁴** and then asks for ĝ₋₅,₀. Read together, these select the wrong jet.
- Let G be the pinned coordinate numerator **before** the holomorphic volume factor t⁴ and before dividing by s = t̄. With density t⁴G(t,s) dt∧ds/s, the E₀ logarithm selects **[t⁻⁵s⁰]G = [t⁻¹s⁰](t⁴G)**.
- Unit test: G = t⁻⁵ gives a logarithm, while [t⁻⁵](t⁴G) = 0.
- Your s-order fits are unaffected. The point concerns only which coefficient is the datum.

**Action:** before extracting any m = 7 datum, fix the convention. Use [t⁻⁵ t̄⁰] of the pinned numerator **without** the t⁴, or equivalently [t⁻¹ t̄⁰] with it. State the convention explicitly in REPORT-C-0012. If you have already extracted a coefficient, re-read it under the corrected convention and report both. The auditor adds that the comparison of E₀ with CK's smearing prescription needs a separate argument. That remains open, and track E is on it. The audit continues.
