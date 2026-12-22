# DIGEST for Urs

Short summary of the supervised two-loop loop. Updated by the controller at milestones.

**18 Nov 2026: loop set up.** Two Codex workers:
- **Track A (anomaly side):** scheme check; parity of the ten-point read; formulation of the supersymmetric-regulator question.
- **Track B (counterterm side):** does the two-loop ∂¹²R⁴ counterterm complete supersymmetrically through ten fields?

Strategy and decision tree: `STEERING.md`. Kill switches: create an empty file `STOP` (end) or `PAUSE` (suspend) in `loop/` (both tracks) or in a track folder (that track only).

**18 Nov, 08:45 UTC: first result (track B).** The two-loop ∂¹²R⁴ counterterm (the divergence of 11D supergravity at exactly the order of our obstruction) does complete supersymmetrically, as a full-superspace integral quartic in the four-form superfield. So the divergence by itself does not force an anomaly. Any two-loop anomaly would have to come from how the regulator treats supersymmetry; that is track A's question. B now independently re-checks the normalization of the cancellation condition.

**18 Nov, 09:20 UTC.**
- Track A proved that the obstruction already survives in the part of the complex up to valence eleven. So a two-loop anomaly that vanishes there rules out cancellation, without needing χ₉.
- Track B independently confirmed the normalization of the cancellation condition (μ = −2, 442368).
- B now computes the key classical object for dimensional reduction: whether, and how, the continued 11D supergravity action fails to be supersymmetric.

**18 Nov, 09:55 UTC: strategic juncture.**
- Track B found that dimensional reduction cannot be made fully consistent for 11D spinors: the trace of the eleven-gamma volume element behaves like the γ₅ problem. The continued supergravity action then fails to be supersymmetric by terms that depend on the chosen prescription.
- So there is no cheap proof that the two-loop anomaly vanishes. This kind of ambiguity is exactly where genuine anomalies live.
- Also: if M-theory exists with the standard low-energy expansion, the project's class-level result implies the two-loop anomaly **must** be nonzero and exactly cancel the obstruction. This is a conditional prediction, not evidence: it identifies what must lift the obstruction if M-theory's low-energy expansion contains nothing beyond supergravity, the local tower and supergravity loops. A computation of the anomaly would test it.
- Track A now tries to isolate the small set of two-loop diagrams where the anomaly can sit, and to make the M-theory argument precise.

**18 Nov, 12:35 UTC: a route opens.**
- Track A showed that in eleven dimensions (no one-loop divergences) the two-loop anomaly is determined by local two-loop divergence data. Those are computable from simple vacuum integrals with a closed formula, and A reproduced the known two-loop four-graviton divergence (438, −53) this way.
- A Green–Schwarz-type characteristic-class formula is ruled out: no suitable 13-form exists.
- Track B found no possible anomaly at 4–6 fields; a candidate first appears at 7 fields.
- Next: A builds the explicit Feynman rules and checks them by rederiving the four-graviton divergence from scratch. Then a pilot computation at the lowest valence that B identifies.

**18 Nov, 16:55 UTC: decision point.** The decisive seven-field computation is fully specified and validated, but measured on this computer it needs weeks to months (one routing family about 8–33 days; the full source plausibly ≥ 65 days). Options:
- (a) a university cluster, which would bring this to hours or a day;
- (b) one attempt at a much faster algorithm (running now);
- (c) stop and write paper 3.


**18 Nov, 17:35 UTC: speedup, but the planned test may be blind.**
- Track A's new algorithm is 435× faster on the benchmark piece (same exact answer); the real overall gain will be smaller.
- Track B found (not yet audited) that any consistent anomaly must read zero on exactly the seven-field data the pilot was going to measure. The obstruction also reads zero there, so the pilot could not tell cancellation from non-cancellation.
- Next: A independently audits B's argument. B looks for where, if anywhere, the obstruction is visible at seven fields. Hold any cluster request until both are in.

**18 Nov, 18:00 UTC.** Track A independently checked B's argument and confirms it (with minor qualifications): the planned seven-field test is only a consistency check of the method, not a decisive test. A's overall speedup at the level of a full polynomial is about 100×. Track B now shows that at seven fields any consistent anomaly, and the obstruction itself, can only live where a momentum goes soft or two momenta become collinear; B is computing there next. No cluster request yet.

**18 Nov, 18:35 UTC.** A's audit report is final: the original seven-field test is only a consistency check. Track B found exactly one possible anomaly direction in the regime where four of the seven particles carry nearly zero momentum. A now checks whether the obstruction itself shows up in that direction; if so, it is a candidate decisive test, and possibly a cheaper one, since only three particles carry hard momenta.

**18 Nov, 19:10 UTC.** The anomaly direction found at 18:35 also turns out blind: the obstruction and any consistent anomaly both read zero there (A and B agree). But B has now found four genuinely new candidate directions, which exist only when some particles are exactly soft. There the obstruction is not forced to vanish. One has an explicit simple form: three soft gravitons at their top curvature times the supersymmetry variation of a fourth. A now computes whether the obstruction shows up there; if yes, that is the first candidate decisive test.

**18 Nov, 20:40 UTC.** The simplest soft candidate (three soft gravitons) is not a usable test: its value can be shifted at will by an allowed change of the lower-order (six-field) data, so it cannot decide anything. A second candidate vanishes by symmetry. Several others remain (B has now listed the complete set at the lowest soft order); A tests the next one, and every candidate must now also pass the "lower-order choice" check.

**18 Nov, 21:20 UTC.** B's seven-field report is in. At seven fields there is at least one genuine anomaly-type class, but it is just an artefact of the freedom in the lower-order data. The obstruction could only show up at seven fields if there were at least a second class. Seven concrete candidate tests remain. A evaluates four of them, and B now evaluates the other three and tries to settle whether a second class exists at all. Separately, the audit of the explicit order-two coefficients passed.

**18 Nov, 22:47 UTC.** The lower-order freedom turns out to be large: it moves at least three independent seven-field directions, and one of the remaining candidate tests (3321) is now ruled out. The obstruction's value on the 3210 test is nonzero, but whether a combination survives all lower-order changes is still open (A and B finishing). The max-effort theorist is at work in parallel.

**18 Nov, 23:20 UTC.** A clear pattern is emerging. Every seven-field test that survives the lower-order freedom reads zero on the obstruction (so far in modular arithmetic). That points towards the obstruction being invisible at seven fields, so a decisive test would be at eight or more fields. Not yet proved; a few cases remain.

**18 Nov, 23:50 UTC.** A single explicit change of the six-field data removes the obstruction from all nine computed seven-field tests (exactly for one of them, modulo a prime for the rest). This strongly suggests the obstruction is invisible at the lowest soft seven-field order. Exact confirmation is next.

**19 Nov, 01:30 UTC.** A's report: none of the lowest-order seven-field tests can see the obstruction; a single lower-order change removes it from all of them (exactly confirmed on three of nine coordinates so far). B found that one more order in the soft expansion gives a complete set of local tests. A now evaluates the obstruction on those.

**19 Nov, 03:00 UTC.** The last of the nine lowest-order seven-field tests is now confirmed exactly: the obstruction is removable from all of them by a change of lower-order data. The next tests (one order higher in the soft momenta, and one newly found direction) are being evaluated.

**19 Nov, 04:05 UTC. Milestone (pending audit):** exactly over the rationals, a single explicit change of the six-field data removes the obstruction from all nine lowest-order seven-field tests. The obstruction is invisible there. The next-order tests and the question whether these tests are complete are in progress.

**19 Nov, 06:30 UTC. New phase.** The theorist's memo turns the question into a finite, well-defined test. It also makes striking conditional predictions via compactification to ten and nine dimensions, using string-theory input. These are now audited independently before anything relies on them. Meanwhile A builds and prices a guaranteed decisive test in eleven dimensions, and B checks a cheap classical prediction of the memo (the obstruction should vanish on a nine-dimensional momentum plane; if it doesn't, cancellation is excluded under one of the memo's arguments).

**19 Nov, 07:45 UTC.** A's key check passed: the theorist's simplified two-loop formula reproduces the known two-loop divergence of 11D supergravity exactly, so the eleven-dimensional decisive test can be built on it. B confirmed that the obstruction is visible on a nine-dimensional momentum plane relative to genuine eleven-dimensional counterterms. That is the theorist's guaranteed detector. Whether it survives even against purely nine-dimensional counterterms (the actual falsification test) is being examined.

**19 Nov, 10:25 UTC. Audit of the theorist's memo is in.** Its mathematical core holds: a finite complete test, a guaranteed decisive detector, and a simplified two-loop formula. The string-based shortcut does not count as independent evidence, because it quietly imports part of the M-theory/IIA duality. Three cheap falsification tests are identified. One of them (the nine-plane test) is already running in track B, where the evidence so far points towards "zero", as the theorist predicted.

**19 Nov, 12:00 UTC.** The cheap six-particle test of the theorist's compactification argument passed: two independently computed nonzero amplitude differences cancel exactly as predicted. This supports one intermediate step of that argument (it could have failed). It says nothing yet about the full eleven-dimensional question.

**19 Nov, 12:35 UTC.** The follow-up confirmed it: an independent string-theory measurement gives exactly the normalization the six-particle test required. So the lower-order matching between pure 11D supergravity on a circle and string theory, assumed in the theorist's argument, is confirmed on this test. The argument's key physical premise (matching the actual quantum anomaly) and the step back up to eleven dimensions are still untested.

**19 Nov, 14:06 UTC. Cost verdict (preliminary).** Directly evaluating the guaranteed decisive eleven-dimensional test is far out of reach: on the order of 10³² CPU-seconds, impossible even on a large cluster. The bottleneck is correcting for the lower-order data, not the top two-loop graphs. Unless a structural shortcut is found, the decisive measurement cannot be done by brute force. This is the stop-rule decision point.

**16:50Z — REPORT-B-0009.** Conditional absolute nine-plane zero (string premises). The 262 released reads do not separate absolutely (exact). New normalized eight-plane component handed to A. No anomaly evaluated; cancellation open. B idle/waiting.

**17:22Z — G2 audit in.** No released error; NOTE-B-0005-9 inconsistency flagged as a pre-release check for the public bound 1472; private-archive replay dependence. Corrections queued.

**17:52Z — check-in.** A (A-0013+0014) heartbeat 17:50Z, unchanged detector priced 3.6e30 worker-s. B (B-0010) heartbeat 17:48Z, notes 1–3. G1, G2 in; G3a restarted; NOTE-9 agent started; archive/ in place.

**19:27Z — check-in.** A picked up A-0016 (pure-spinor route; notes 1–2: CK leaves a spacetime UV cutoff after pure-spinor regularization; both 11D singular strata checked). B on B-0010 (note 12: three-normal covariant singlet detector at ten fields; ghost benchmark agrees two ways; pricing next). NOTE-9 agent: last handoff 18:30Z (interim).

**19:42Z — REPORT-note9 in.** Inconsistency real and localized; 1472 'open risk'; held bounds invalid; P1 planned for B after B-0010.

**19:59Z — check-in.** A on A-0016 (notes 1–6; literature matrix and free BV comparison next). B on B-0010 (notes 15–17: the detector read vanishes on every adapted Killing background while a regular ten-field contact reads nonzero → covariant Killing-background evaluation cannot see the read; full separable heat schedule over budget; heading to (b)/(c)).

**20:40Z — REPORT-A-0016 in: (c) undecided; possible breaking loci identified. A-0017 issued (face tests + own proposals).**

**21:10Z — REPORT-B-0010 in: (c). B-0011 (NOTE-9 P1) issued. A on A-0017 (Cartan defect cancels on annulus by a common cyclic extension; explicit corner current left; analyzing the corner).**

**21:40Z — B ALERT: gap in the argument for the public bound 1472 (case B). Public release untouched; Urs to decide in the morning. B continues (B-0012).**

**21:50Z — REPORT-A-0017 in: (c). A-0018 issued: Hamiltonian/BFV descent pilot (A's own strategy 1).**

**22:08Z — check-in.** A on A-0018: normalized pair functional written in canonical variables; reads one on the released reference (787 graph identities, 430 homogeneous directions checked); benchmarking the pure gravitational canonical contraction next. B resumed on B-0011/0012: 'undressed dimension argument gives 542, incl. a 653-dim true contact image' (to be verified; report pending).

**22:50Z — A-0018 (b): Hamiltonian row exists; lower calibration again the wall. B-0011/12: 1472 proof broken, new single-agent bound ≤ 542. Issued A-0019 (lower-calibration bottleneck) and B-0013 (B's own strategy).**

**23:12Z — plans in.** A19 backward support analysis (null-slice character count 1.2e17 candidate rows; working on a nine-field invariant). B13: charged-KK extension of the two-torus modular argument toward a ten-plane primitive (long shot; conditional on compact QAP).

**23:50Z — B-0013 (b): first test whose quantum side is one-loop with an insertion (conditional on compact premises). B-0014 issued: premises, lower calibration, end-to-end price. A on A-0019 (a nine-wave rigid lower measurement is forced for the actual upper: explicit D⁹R²F⁷ boundary).**

**00:15Z — check-in.** A on A-0019 (notes 1–9; rank-262 certificates independently rechecked; a rank-four Gram domain retains every ordinary ten-point slope and regular seven/nine-point soft tests). B on B-0014 (notes 1–4; measured a hard two-antifield KK block, an inserted source bubble, its continued Euler pole and a finite nonlocal lower bracket).

**00:46Z — check-in.** A on A-0019 (notes 10–14: two-chart upper, 12 rational Gram directions, 1,737,468 channel masses certified nonzero). B on B-0014 (notes 5–6: sourced KK and Ward benchmarks done; protected primary-row proof complete; Spin(10) character dimensions running).

**01:25Z — A-0019 (b): forecast 4.0e24 worker-s (×2e5 reduction). B-0014 (c): one-circle test blocked by calibration (4e23 readings). Issued A-0020 (reduce further) and B-0015 (lower bound on support); cutoff 04:15Z.**

**01:55Z — check-in.** B15 interim lower bound ~1.09e12 (dictionary to be clarified; soft-trade loophole); supplement B-0016 sent. A20 working (smaller nine-field capacity).

**02:22Z — check-in.** A20: all three low off-shell grades removable; ceiling now 348,245,749 lower + 2,749,824 upper readings (from 1.16e12; graph price pending). B15: minimum shorter-field support on unrestricted regular ten-field products is exactly zero (total upper ceiling 4.9e14); B-0016 received; total-work bound pending.

**02:55Z — check-in.** A20: 6,902,896 strict four-plane ninth-field directions after full-crossing Ward; normal-jet terms still matter. B15: claims ≥1.83e14 total readings for all generic raw detectors — conflicts with A20 interim ceiling unless dictionaries differ; B-0017 asks B to reconcile.

**03:28Z — B15/16/17 in.** Raw generic floor 1.83e14 (off-shell dictionary); physical-product dictionary: ≥291 proved, A20 ceiling ~6e6. Feasibility now rests on per-reading quantum cost (A20 report due 04:15Z). B waiting.

**04:05Z — A-0020 (b): 6.18e6 readings, forecast 1.2e19 worker-s (gap 1e10). A-0021 (per-reading cost) and B-0018 (independent check of A20) issued, cutoff 07:05Z.**

**04:31Z — check-in.** A21: all 26 neutral path zeros survive at the constant-term centers; a nonzero Pauli subfamily integrated on physical 5H4ψ worst-weight data. B18: A20's normal and angular capacities, all 186,372 rational masses and the 3/1408 target verified independently so far; a rank-two ambient quartic refinement noted. Audits G3b/G4a/G4b not yet started (awaiting Urs).

**05:03Z — B-0018: A20 independently confirmed. A21 interim forecast 6.2e16 worker-s.**

**05:35Z — check-in.** B picked up B-0019. A21 interim: mixed-rank pooled forecast 2.15e16 worker-s; ≤ 607,894 generic reads; remaining low-rank reads fit 9,105 common momentum tuples. Track C not yet started (Urs ~06:20Z).

**06:06Z — check-in.** A21 forecast 1.10e16 worker-s (shared rank-five sites). B19: full-rank eight-plane lower probes proved unnecessary; nine-field shared-site bound ~7,977 hard backgrounds + 163 off-centre tuples. C and audits not started yet.

**06:38Z — check-in.** A21 forecast 9.1e15 worker-s (43-site dual removes the second chart). B19 notes 1–5 (curved Pauli exchange at both lower fixtures). G3b auditor running; G4a, G4b, C not yet started.
