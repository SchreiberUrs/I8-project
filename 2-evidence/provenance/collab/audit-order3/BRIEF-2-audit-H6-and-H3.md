# Brief 2 for the auditor: H6 and the foundations of H3

Your D8/D9 audit is accepted: items 1–4 pass under the stated hypotheses, item 6 passes exact replay, and item 5 remained a gap. The main line has since submitted a proof of H6, in collab/certificates/order3-H6/H6.md (handoffs 20261117T074312Z and 20261117T081907Z). Your 32 directly generated upper tensors, all pairing to zero, are good independent support.

Audit, writing collab/audit-order3/AUDIT-H6-H3.md with a verdict per item:
1. **The upper bound.** The truncated Euler characteristic bound dim J ≤ 430 (global-bound.json). Check the complex, the truncation and the arithmetic independently.
2. **Saturation.** The block-triangular minor attaining 430 (saturation.json), recomputed with your own code.
3. **The 654 direction.** Three local graph terms pass the local Ward and four-plane tests but pair to 654 mod 1009; they are excluded only by global extendibility. Verify independently that no global positive joint lift exists for this direction. State exactly which global property (permutation covariance including the charged legs, other polarizations, conservation, Ward closure, positivity, polynomiality) kills it.
4. **Foundations of H3**, after items 1–3. Check the imported lemmas behind dual independence and the weight ceilings: Nov 9 150522Z, 150754Z, 151024Z, plus the polynomial-extension argument in order2/arguments/order3-physical-contact-interface.md ("Extension in the hard momenta"). These now carry the weight of the order-three argument.

Same rules as Brief 1: stop and report at once on an error; work only in collab/audit-order3/; use scratch directories outside collab; progress notes every 2–3 hours.
