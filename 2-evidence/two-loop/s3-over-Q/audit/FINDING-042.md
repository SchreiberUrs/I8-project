# FINDING-042: literature: the citations are right, but the record misses the closest precedent (Costello–Li 2019, a one-loop Green–Schwarz-type test of a twisted type I theory), and two sentences say slightly more than their sources

**Severity:** minor (FOLLOWUP-002 item 3). The note's scoped sentence on the 11d twisted theory stands. The approved abstract sentence is for Urs.

**Location.** Note §1.1 ¶4 (`src/sec-intro.tex` l. 10); `drafts/…/s3-over-Q/LITERATURE-CHECK.md` items 1, 3 and 5; abstract v5, sentence 9.

**Checked (S3 auditor, third pass; arXiv abstract pages, two PDFs, one catalogue record).**
- **Costello–Li**, "Twisted supergravity and its quantization", arXiv:1606.00365, v1 1 June 2016. Correct. Its definition is as LITERATURE-CHECK item 1 says.
- **Costello**, "Holography and Koszul duality: the example of the M2 brane", arXiv:1705.02500, v1 6 May 2017. Correct: Koszul duality "to all orders in perturbation theory", for M2 branes in an Ω-background.
- **Oh–Zhou**, "Feynman diagrams and Ω-deformed M-theory", arXiv:2002.07343, v1 18 Feb 2020, DOI 10.21468/SciPostPhys.10.2.029. Correct.
- **RSW**, arXiv:2111.03049, v1 4 Nov 2021, DOI 10.1007/s00220-023-04745-2: Commun. Math. Phys. 402 (2), 1103–1166 (2023). Correct. Theorem 1.4 (§1.6) is the one-loop quantization on ℂ⁵ × ℝ, finite and anomaly-free, with higher orders left to future work. The paper does not mention R⁴ or C∧I₈. LITERATURE-CHECK item 2 is right.
- **Costello 2016**, arXiv:1610.04144: correct.

**Points.**
1. **Missing precedent.** K. Costello and S. Li, "Anomaly cancellation in the topological string", arXiv:1905.09269 (v1 22 May 2019). In the abstract, a type I version of Kodaira–Spencer theory in complex dimension 5 couples consistently at the quantum level only to holomorphic Chern–Simons theory with gauge group SO(32). At one loop the mechanism parallels Green–Schwarz, and the coupled system is conjectured to be a localization of the physical type I string. This is a loop-level test of a twisted supergravity against an anomaly-cancellation condition of the physical theory. The Green–Schwarz coupling B∧X₈ involved is the ten-dimensional analogue of C∧I₈. It concerns 10d type I, not the 11d twist, so the note's sentence ("the twisted theory had not been compared with loop-level higher-derivative couplings of the physical theory") stays true. But LITERATURE-CHECK item 5 says "Nothing else found", and a reader who knows this paper will want it named. It is the nearest precedent for what S3 does.
2. **"Proposed by Costello and Li as a way to compute protected quantities"** (§1.1 ¶4). The Costello–Li abstract does not say this. Their §1 ties twisting to BPS operators of the physical theory and to exact computations, and it motivates twisted supergravity mainly as a route to twisted forms of AdS/CFT. "Protected quantities" is a fair gloss, but LITERATURE-CHECK item 1 records only the definition, so the motivation has no recorded source. The approved abstract has "proposed and mainly motivated as a way to compute protected parts of the physical theory"; twisted holography is a computation of protected sectors, so I find that defensible.
3. **Oh–Zhou.** Their abstract derives "the simplest commutation relations" of the M2- and M5-brane algebras and reproduces them by one-loop diagrams. The note's "loop computations reproduce protected M2- and M5-brane operator algebras" is slightly stronger. LITERATURE-CHECK item 3 ("reproduce the commutation relations") drops "simplest".

**Suggested fix.**
- LITERATURE-CHECK item 5 (or a new item 6): add Costello–Li 1905.09269 with one sentence on how it bears: a one-loop Green–Schwarz-type test of a twisted type I theory in ten dimensions, not of the 11d twist and not against R⁴ or C∧I₈. Consider citing it in §1.1 ¶4: "… and in ten dimensions a twisted type I theory reproduces the Green–Schwarz condition at one loop [CostelloLi2019]".
- §1.1 ¶4: "Twisted supergravity was proposed by Costello and Li [CostelloLi2016], by analogy with twisted field theories, which capture protected (BPS) sectors and allow exact computations; its main use has been twisted holography". Record the §1 basis in LITERATURE-CHECK item 1.
- §1.1 ¶4: "loop computations reproduce the defining relations of protected M2- and M5-brane operator algebras" (or "the simplest commutation relations").
