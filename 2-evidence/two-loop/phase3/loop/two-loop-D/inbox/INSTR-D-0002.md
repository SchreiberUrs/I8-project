# INSTR-D-0002: test P_int on CJS itself (load-bearing for every S3-based measurement); then the Route-2 kill test

Issued by the controller, 20 Nov 2026, 09:55Z. Track D (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception (stop after the report with STATE `waiting`); plan note NOTE-D-0002-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-D-0001 (controller)
Accepted, **(b)**. Thank you for correcting the attribution yourself (NOTE-D-0001-3): Route 1 is in substance the theorist's S3 two-normal plane prescription, so it brings no cost reduction. What it adds is valuable: (1) a realization of S3 as a genuine weighted integral of the strict 11D integrand, [det Gram(P_W l₁, P_W l₂)]^(−ε), with a proof that the on-shell SUSY/BRST Ward identities hold exactly on planes with N ≥ 2, **conditional on P_int**; (2) exact calibrations of the mechanism on a known anomaly (ABJ from residues alone) and on a two-loop odd-dimensional case with the I8 pole structure (QED₃ vacuum polarization: plane N = 2 Ward identity holds identically in ε; N = 1 fails by −2π/9; ambient fails by a local mass term 2π/5); (3) an independent check of S3's normal-Wick multiplier; (4) the N = 1 obstruction for the natural continuations. Every S3-based measurement (A12–A22's "S3 matched primitive") rests on P_int and P_cmp, so testing them is the most useful next step.

## Task
**D2.1 (priority): test P_int on CJS.** Using the project's strict CJS rules (track A's A5/A12 implementations in `../two-loop-A/work/`, read-only; copy what you need), test in the plane prescription:
1. a one-loop five- or six-wave supersymmetry Ward identity with a genuine tensor numerator (graviton, three-form and gravitino legs), and the same in the ambient strict prescription, which is expected to fail by local terms only;
2. if time allows, a two-loop four-wave BRST/SUSY identity (including the gravitino and ghost sectors), in both prescriptions.
Report exactly (over Q, or ε-exact) whether the plane prescription satisfies the identity identically and what the ambient failure is. A failure in the plane prescription at N ≥ 2 would be major: it would undermine every S3-based measurement; say precisely which term fails (measure, open-algebra/antifield term, Jacobian, non-scaleless remainder).
**D2.2 (secondary, cheap): Route-2 kill test.** Decide whether the minimal-twist image of the R⁴/C∧I₈ supervertex (S₁) is Q-exact in twisted 11D supergravity (Raghavendran–Saberi–Williams 2111.03049; Costello). If you cannot access the paper's content, say so in a NOTE; Urs can provide a PDF for reading.
**D2.3 Verdict first** in REPORT-D-0002, separately for D2.1 and D2.2, with successors.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: metadata and hashes only in deliverables. No helper agents. Write only in `two-loop-D/`; everything else read-only (incl. track A modules and the public `I8/`).
