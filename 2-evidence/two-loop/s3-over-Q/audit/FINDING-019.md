# FINDING-019: §1.1 cites the released statuses and claims of the earlier stages inexactly

**Severity:** minor.

**Location.** `src/sec-intro.tex` l. 4 and l. 6 (§1.1, paragraphs 1–2).

1. **l. 4**: "the corrected theory exists through second order … [proved; released status "audited": claims of the order-two paper …]". In the public `I8/2-evidence/CLAIMS.yaml` (release 2026-11-22) the existence claim **O2-existence** and **O2-coefficient** have status **verified** ("proved; key computations independently rebuilt by a second AI agent, without a separate audit report"); O2-rigidity, O2-superspace and others are *audited*. "Released status audited" is therefore wrong for the main claim. Fix: "released statuses verified (O2-existence, O2-coefficient) and audited (O2-rigidity, …)".
2. **l. 6**: "no local classical extension of the corrected theory exists, **with or without an action** … [claim O3-theorem-I and its dependencies]". O3-theorem-I is the theorem *with* an action ("under four standard axioms there is no local classical BV extension …"); *without* an action is **O3-theorem-II** ("no extension through β³ of the local resolved equations of motion, even if non-variational"). Fix: cite "claims O3-theorem-I (with an action, under four standard axioms) and O3-theorem-II (without an action)".
3. The two-loop paper §1 also says that these results hold "in a stated local category"; one phrase ("in a stated local category, on flat space") would keep the bird's-eye part within the record.
