# Brief: is the order-three obstruction cancelled at two loops? (stage 1: formulation and feasibility)

Written by Claude for a fresh Codex agent, 17 Nov 2026. You join a research project, led by Urs, on the C∧I_8 (R^4) deformation of eleven-dimensional supergravity.

## Background (read first)
The public release is in the folder `I8/` (Dropbox "nLab materials/I8"):
- 1-papers/I8-project-overview.pdf: start with §2.2 (Theorem 2.6, "Outcome") and §4;
- 1-papers/I8-order-two-paper.pdf and I8-order-three-paper.pdf;
- 2-evidence/CLAIMS.yaml and README-for-agents.md: claims, audits, replay code;
- 2-evidence/provenance/collab/: the research log.
Main facts:
- The I_8 deformation exists and is unique classically through order β², and the forced D^6R^4 coefficient 3/10 matches M-theory.
- At order β³ (weight ℓ_P^18) there is **no local classical extension**. A ten-particle Ward identity at totally isotropic momenta pairs to a nonzero value: an integer functional that is 950 mod 1009 on the lower source and 0 on every allowed upper term. This holds with or without an action, in the one-scale expansion, and in superspace. It is audited by independent AI agents, not yet reviewed by humans.

## The question
The theorem uses the **classical** master equation {S,S} = 0. In M-theory β is not independent of ħ: β ∝ ℓ_P^6 ∝ (ħG)^{2/3}, so β³ ∝ (ħG)² is exactly the **two-loop** order. The physically relevant condition is the quantum master equation {S,S} = 2iħΔS, or equivalently the supersymmetry Ward identities of the full amplitude at fixed power of ℓ_P.

At order ħ² the full amplitude receives tree diagrams with β³ worth of vertices, and two-loop diagrams of **pure** 11D supergravity (β⁰). One-loop terms would need a vertex of order β^{3/2}, which does not exist. Hence the classical obstruction can be cancelled only if **pure 11D supergravity has a local two-loop supersymmetry anomaly** in the same cohomology class: ghost number one, weight ℓ_P^18, with nonzero pairing on the ten-point test. That would be a Green–Schwarz-type mechanism at two loops, and cancellation would fix the coefficient β in Planck units. Our prior is that no such anomaly exists (odd dimension, no chiral fields), but this has not been checked. **Treat it as open.**

## Stage 1 tasks (verdict for each: established / argued / open)
**Q1. Precise formulation.**
- State the quantum master equation setting for 11D supergravity with the β-corrections when β is tied to ħ: what "anomaly" means here (Wess–Zumino consistent local class in H^1 at weight 18), and how it would enter the ten-point Ward identity.
- Check the counting claim above: exactly which diagram classes contribute at ħ², including one-loop diagrams with insertions of the ħ-dependent β-vertices, and counterterms.
- State precisely what "cancellation of the obstruction" would require.

**Q2. Literature.** What is known about two-loop 11D supergravity and its supersymmetry Ward identities, and about anomalies in odd dimensions and in supergravity? For each item give the result and its scope, and whether it bears on Ward identities beyond four points. Include at least:
- Bern–Dixon–Dunbar–Perelstein–Rozowsky (two-loop amplitudes, hep-th/9802162);
- Deser–Seminara (two-loop counterterms in D = 11);
- Green–Gutperle–Vanhove and Green–Russo–Vanhove (R^4 and D^6R^4 from loops in 11D);
- general results on supersymmetry anomalies and their absence or presence, and regularization of supergravity, gravitini and the Chern–Simons term in odd dimensions.

**Q3. Structural arguments.**
- Is there a supersymmetry-preserving regularization of 11D supergravity at two loops? Dimensional reduction has known inconsistencies, and the CGG Chern–Simons term carries an ε-tensor.
- Do unitarity-based constructions guarantee the Ward identities of the cut-constructible part? Is the remaining ambiguity exactly local counterterms?
- Is an anomaly visible only at higher points, given that four-point amplitudes satisfy the Ward identities automatically through δ^16(Q)?
Give the strongest argument for and against a two-loop anomaly in our class.

**Q4. The cheapest decisive computation.** Design the cheapest computation that would decide whether pure 11D supergravity has a two-loop supersymmetry anomaly with nonzero pairing on our ten-point functional. Candidates include:
- a cohomological route: the space of candidate anomalies at weight 18, ghost number one, restricted to the ten-point extremal test, and whether it is one-dimensional along our obstruction;
- a unitarity/cut route: the Ward violation of the cut-constructible two-loop integrand projected to the extremal sector at isotropic kinematics;
- a regularization-dependence route.
Estimate size and cost honestly. If no route is feasible, say why.

**Q5. A consistency check.** If an anomaly cancelled the obstruction, β³ would be fixed against a two-loop number. Is there a known M-theory value of the R^4 / C∧I_8 coefficient in Planck units that such a relation would have to reproduce? Give the value and its source.

## Output and rules
- Deliverable: `TWO-LOOP-STAGE1.md` in this folder (I8-workspace/work/two-loop/). Start with a one-paragraph verdict and recommendation (proceed to computation / not feasible / evidence already decides), then Q1–Q5.
- Post handoffs in `handoffs/` after each Q and every 2–3 hours, each ending with a short "Strategy reflection". Continue without waiting; follow DECISION lines in `reviews/`.
- **If you find a published result that decides the question (an anomaly exists, or a theorem excludes it in our class), report it at once.**
- Read the public `I8/` folder but **never modify it**. Work only in I8-workspace/work/two-loop/. Scratch elsewhere, deleted when done; never extract the large archives in I8-workspace wholesale.
- No parity or anomaly-cancellation prejudice. Exact arithmetic for any computation. High effort; no helper agents.
