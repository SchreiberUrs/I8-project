# FINDING-010: two labels outside the note's vocabulary; "forecast" and "open" used outside their definitions

**Severity:** minor.

Systematic extraction of all 125 `\st{…}` labels (checked, S3 auditor): checked 39, reported 32, proved 17, conditional 14, open 14, forecast 4, heuristic 3, **audited 1, derived 1**.

1. `sec-intro.tex` l. 4: `\st{audited, released claims O3-theorem-I …}`. "audited" is a *status* of the public CLAIMS.yaml, not one of the seven labels of §1.4. Fix: `\st{proved and audited (released status "audited"): …}` or add to §1.4: "statuses quoted from CLAIMS.yaml (audited, verified, derived) keep their meaning there".
2. `sec-target.tex` l. 11: `\st{derived after the readout, conditional; …}`. Fix: `\st{conditional; derived after the readout; …}` (lead with a vocabulary label).
3. `sec-scope.tex` l. 17: "Its outcome … will be recorded … `\st{forecast}`" — §1.4 defines forecast as "a predicted running time or cost, never a measured cost". This is a statement of intent; label it `reported` (the plan of the workspace) or drop the label.
4. `open` is attached to sentences that are themselves facts or conditional statements, e.g. abstract: "even granting all of these, the twisted test is a necessary condition only `[open]`" (this is the *conditional* statement of T2-twisted-reformulation; what is open is cancellation); §7.1 "In particular it is not a statement of cancellation … `[open]`". Suggest `[conditional]` for the first and moving `[open]` onto "cancellation in M-theory" in the second.
5. Several labels combine words ("proved and checked", "checked twice, with the target known", "proved / checked"). Fine, but §1.4 could say that a label may carry qualifiers after the first word.
