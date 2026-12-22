# FINDING-018: §1.1 says a two-loop anomaly is "what is left" once a classical repair is excluded; the two-loop paper restricts the question and needs a matched coupling

**Severity:** should fix (bird's-eye part says more than the record; FOLLOWUP-001 item 2).

**Location.** Note `src/sec-intro.tex` l. 6 (§1.1, paragraph 2): "A classical repair is excluded, so what is left is a quantum one: a two-loop quantum anomaly of the right form and size could cancel the obstruction \cite{I8TwoLoop} [reported: two-loop paper, §1 and §3]". FOLLOWUP-002 B1 asked for "the two-loop anomaly as the only way out"; the writer's wording carries that framing.

**What the record says (read by the S3 auditor; reported).** Public two-loop paper `I8/1-papers/src/two-loop/sec-intro.tex` §1.1:
- the classical results hold "in a stated local category";
- "With Wilson coefficients held fixed, ħ grades the Ward identity independently of the length, and a two-loop term cannot cancel a coefficient of ħ⁰. **If instead** the characteristic coupling is matched to the Planck scale, β = b(ħκ₁₁²)^{2/3}, the classical cubic order and the two-loop order meet." The two-loop question is posed on that matched branch;
- "The question is local and perturbative. … Global flux quantization, boundaries, extra light states and genuinely new nonlocal terms are separate physical inputs and lie outside it."

So the paper does not say that a two-loop anomaly is all that is left. It says that, *within* local perturbative eleven-dimensional supergravity with the CJS field content and *on the matched branch*, the two-loop anomaly is the sector that can meet the obstruction ("the ħ-counting at fixed matched branch leaves exactly two sectors", §1.2 item 1). The matching β = b(ħκ²)^{2/3} is not mentioned anywhere in the note (grep "matched", "Planck": only l. 6).

**Suggested fix.** "A classical repair is excluded. Within local, perturbative eleven-dimensional supergravity, and if the deformation parameter is tied to the Planck scale (β ∝ (ħκ₁₁²)^{2/3}), the order-β³ obstruction meets the two-loop order, and a two-loop quantum anomaly of the right form and size could cancel it \cite[§1]{I8TwoLoop} [reported]. Extra light states, nonlocal terms and global effects lie outside this question." The abstract's sentence ("the failure has exactly the form that a two-loop quantum anomaly could repair") is modal and does not say "only"; I find it supported.
