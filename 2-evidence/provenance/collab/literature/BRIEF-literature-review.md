# Brief: literature review for the I8 all-order project

You are a research assistant doing a focused literature review for a mathematical physics project. You do not need to read the project files. Everything you need is below. Write your report to:

`I8/collab\literature\` (request access to this folder), as a markdown file named `YYYYMMDDTHHMMSSZ-literature-review.md` (UTC time).

## Background (what the project is doing)

The project tries to prove that the eleven-dimensional supergravity action admits a **formal deformation to all orders** in a parameter beta, starting from the first-order higher-derivative deformation associated with the I8 / R^4 coupling. In BV language: solve the classical master equation order by order, S = S0 + sum beta^n S_n, with local S_n. At order n the obstruction is a class in local BV cohomology (ghost number one) of weight 6n + 2. Order one (R^4) and order two (D^6R^4, with the M-theory coefficient ratio 3/10) are established under audited hypotheses.

The current proof strategy works with **on-shell supersymmetric Ward identities for amplitudes**. The obstruction at order n is identified with a class in degree-one cohomology of the rigid supercharges Q_alpha (32 components), acting on a module M of polynomial amplitudes in conserved null momenta p_1, ..., p_m. Key facts the project has established or uses:

- The obstruction module is annihilated by (H^2)^16 for every H = sum a_i p_i, hence is **supported on totally isotropic momentum configurations**: all p_i lie in a totally isotropic (complex) subspace of rank r <= 5.
- Local analysis by rank r. Nonzero local obstructions are possible only at a few special multiplicities (for example m = 2n + 4 at rank five). Several strata are already excluded.
- The remaining open strata are: (i) **collinear configurations** (rank one: all momenta proportional to one null vector), and (ii) **soft configurations** (one or more p_i = 0, including all momenta zero).
- A related open question is a mechanism making the obstruction vanish **uniformly in the order n**, plausibly through factorization (sewing of lower-order amplitudes on channel poles) and attaching extra classical legs.

## Questions (in priority order)

1. **Soft theorems with higher-derivative corrections.** For gravity and supergravity amplitudes, especially with R^4, D^4R^4, D^6R^4 or general higher-derivative operators, and in general dimension D (ideally D = 11): which orders of the soft-graviton (and soft-gravitino, soft-three-form) expansion are universal, and which receive corrections from which operators? Are there results stating that an amplitude with a soft leg is determined by lower-point amplitudes up to a given order, in a way that holds at every order in the higher-derivative expansion? Include multi-soft results if available.
2. **Collinear limits.** What is known about collinear (and multi-collinear) limits of gravity and supergravity amplitudes in higher dimensions, including with higher-derivative corrections? For example: absence of collinear singularities for real momenta in gravity, splitting functions, and behaviour when all momenta are mutually collinear (complex kinematics, totally isotropic configurations).
3. **Supersymmetric Ward identities on degenerate kinematics.** Results on solving on-shell SUSY Ward identities for maximal supergravity amplitudes (in 4D via superamplitudes and in higher D), and in particular on what happens at degenerate kinematics where the supercharges do not act freely (momenta spanning totally isotropic subspaces). Any commutative-algebra or local-cohomology treatment of amplitudes or SUSY Ward identities.
4. **Classification of supervertices and higher-derivative supersymmetric invariants.** Wang and Yin (arXiv:1502.03810, 1505.05861) and follow-ups: F-term versus D-term supervertices, the statement that F-terms occur only at 8, 12 and 14 derivatives in maximal supergravity, the 11D status, and any later proofs or counterexamples. Results by Bossard, Howe, Stelle, Vanhove, Cederwall and others on superspace or pure-spinor constructions of higher-derivative invariants in 10D and 11D.
5. **All-order existence and deformation theory.** Rigorous all-order existence results for higher-derivative deformations of supersymmetric theories, for example non-abelian Born–Infeld in a pure-spinor framework (Cederwall and Karlsson?), Movshev–Schwarz deformations of 10D SYM, BV local cohomology of supergravity (Barnich, Brandt, Henneaux), and homotopy-algebraic (L-infinity) deformation-theoretic arguments that reduce all-order existence to vanishing of a cohomology group in a range of weights.

## Requirements

- **Never invent a citation.** Give arXiv identifiers or DOIs only after checking them with web search or fetch. If you cannot verify a reference, say so explicitly.
- For each key result give: the precise statement and its conditions (dimension, field content, kinematics, which operators), a short verbatim quote where possible, and a label: **[R]** proved, **[L]** stated in the literature without complete proof, **[H]** heuristic.
- Give a one-paragraph **relevance assessment** for each question: does the literature supply a tool that could close the collinear or soft strata uniformly in n, or a uniform-in-n mechanism? Say clearly when nothing relevant exists.
- Start the report with a summary of at most one page listing the three to five most useful findings for the project, then the detailed sections.
- Keep it focused. Depth on the questions above matters more than breadth.
