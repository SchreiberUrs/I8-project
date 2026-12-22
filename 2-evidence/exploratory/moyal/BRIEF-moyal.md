# Brief: a conceptual explanation of the order-three obstruction (exploratory)

Written by Claude, 17 Nov 2026, for a fresh Codex agent. Exploratory research; there is no guaranteed outcome.

## Background (public release I8/, read-only)
- The I_8 deformation of 11D supergravity exists through order β², with the D^6R^4 coefficient 3/10, and is obstructed at β³. 1-papers/: overview §2.2 and §4, plus the order-two and order-three papers.
- In the rank-five sector (momenta in a totally isotropic five-plane) the extremal corrections are governed by a Moyal-type series: on plane Hamiltonians with structure factor exp(t·det(k,l)), the rooted coefficients are p_i = (6p_1)^i/(2i+1)!, with p_1 = −tr C²/2 for a transverse linear flux C. Its second coefficient reproduces 3/10 (p_2 = (3/10)p_1²), and p_3 = 3p_1³/70 is forced at order three. Sources: 2-evidence/provenance/collab/certificates/rank5-uniform-theorem.md, order2/AUDIT-rank5.md §4, and the order-three paper's Appendix C ("strict-plane control"). On the strict plane sector this structure is consistent at order three (the classical and mixed contributions cancel). The obstruction comes from the off-plane extremal sector, at ten legs.
- Earlier findings to respect, from provenance/collab/STATUS.md and the reviews: a scalar curvature-dependent Moyal product misses a first-order component; an associative or A∞ structure on the minimal fields has an associator of value 1/4 that no higher product absorbs; the rank-five reduced obstruction lives in E(5,10)-relative cohomology, on the line w − 5D = −60.

## Question
Is there a short conceptual reason why the third order fails? For example:
- the rank-five sector carries a deformation-quantization-like structure (Moyal, or a related star product or L∞/A∞ structure) that is consistent on the plane but cannot be extended off the plane beyond second order;
- a representation-theoretic invariant (of SL(5), E(5,10) or the isotropic-plane stabilizer) that is forced to be nonzero at order three;
- a link between the value 3/10 and the failure at order three.

## Tasks
M1. Survey the existing structural facts above. State precisely what algebraic structure the rank-five extremal currents carry (the dg Lie algebra (J, δ_corr, [ , ]) with its Maurer–Cartan recursion) and how the Moyal section sits in it.
M2. Test candidate explanations on the exact data. Each candidate must reproduce the vanishing at orders one and two and the nonzero order-three residual (950 mod 1009, or a structurally meaningful invariant of it).
M3. If you find an explanation, state it as a proposition with a proof, or as a conjecture with its exact evidence. If not, record which candidates are refuted and why.

## Output and rules
- MOYAL.md in this folder: a verdict paragraph first, then M1–M3.
- Handoffs every 2–3 hours, each with a short "Strategy reflection". Budget about 8 hours.
- Public I8/ read-only. Exact arithmetic. No helper agents.
- Refuted ideas are valuable. Record them precisely.
