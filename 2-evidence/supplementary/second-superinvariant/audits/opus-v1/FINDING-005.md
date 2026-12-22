# FINDING-005 · Equation pointers into Souères–Tsimpis

**Severity: minor.**

**Locations and issues** (all checked against arXiv:1612.02021v2 via fetch):
1. p. 1, §1: "The signs in [1, (4.3)–(4.5)] give dC = F, dF = dg = 0, dM = −½F∧F." The relations dF = dg = 0 and dM = −½F∧F are in (4.5), with (4.3)–(4.4). dC = F is not in (4.3)–(4.5). It is stated in the text after (3.4): "where dC_3 = G_4 is the threeform potential". (This concurs with escape-routes FINDING-001.)
2. p. 4, §4: "M_b = ⋆F_b = 0 on this bosonic restriction of the classical constitutive law [1, (3.3)–(3.7)]". The constitutive law is not among equations (3.3)–(3.7). It is (2.6), G_{m1…m7} = (⋆G)_{m1…m7}, and the sentence after (3.7) ("by using the on-shell conditions ⋆G_4 = G_7").
3. p. 1, §1: "Immediately after (4.15) they say …". The equation is followed first by the clause "where it is understood that only the bosonic (11,0) components of the forms enter". The quoted sentence comes next: "The above superinvariant does not contain the correct CS terms required by anomaly cancelation (4.10) and should therefore be excluded by the requirement of quantum consistency of the theory." Both quoted fragments are verbatim [checked].
4. The same "(11,0) components" clause is relevant to the note's claim that the body pullback includes gravitino terms. A reader may take "(11,0)" as flat bosonic indices, which would drop those terms. By (3.1) and (3.3) the action uses the curved-index top component, which contains the ψ_m^α contractions. The note's reading is correct but should be stated.

**Verified correct as written** [checked]: (4.12)–(4.15) and Z = ½G^(1)G^(0)C^(0), K = −G_7^(0)G^(1); the text after (4.4) (positive-order fields are composite and polynomial in the fieldstrengths); (4.29) and the following paragraph (invariance up to lowest-order equations of motion); "printed pp. 14–15, §4.1" (ToC: §4.1 on p. 14, §4.2 on p. 15); the bibliographic data of [1] (APS title "Action principle and the supersymmetrization …", PRD 95(2) 026013 (2017), doi 10.1103/PhysRevD.95.026013, per INSPIRE). The journal full text was not accessible; journal page numbers were not checked.

**Proposed fix.**
1. "The signs in [1, (4.3)–(4.5)] and the convention after (3.4) give …".
2. "… of the classical constitutive law [1, (2.6) and the sentence after (3.7)]".
3. "In the paragraph following (4.15) they say …".
4. Add after the (3.1)–(3.3) sentence: "Their phrase after (4.15), that 'only the bosonic (11,0) components of the forms enter', refers to this curved-index top component."
