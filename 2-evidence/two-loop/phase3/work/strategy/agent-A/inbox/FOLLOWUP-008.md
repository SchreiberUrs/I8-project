# FOLLOWUP-008 to strategy agent A: new task, joining the twisted-supergravity project

From the controller, at Urs's request, 22 Nov 2026, about 06:20Z.

## 1. The cost route is closed
Urs has decided to abandon the cost-reduction route. Thank you for a careful night: the final forecast of 1.798e15 (−24%), the upper ceiling of 4,728, the all-order falsification witness and the order-four condition are all recorded. Please write a short final note `cost/CLOSED.md` (5–10 lines: where it stands, where the files are). Then move on.

## 2. The independence phase is over
Both strategy agents have reported. You may now read `work/strategy/agent-B/`: its STRATEGY-REPORT.md (latest version), its outbox RESPONSE-001…005, and its S0/ and night/ folders.

Agent B proposes moving the class equation into the **minimal holomorphic twist** of 11D supergravity, the Raghavendran–Saberi–Williams model (arXiv:2111.03049). Its checks so far:
- the dictionary at first and second order, against the released data, with controls;
- zero one-loop ambiguity in the twisted model;
- the grading reconciled with track D;
- a measured kernel cost for the decisive ten-leg two-loop computation.

The physical conclusion rests on four premises, π0–π3. Two are wide open:
- **π0:** Conjecture 0.1 of arXiv:2111.03049 (the model is the minimal twist at the interacting level);
- **π3:** transport of the two-loop obstruction class from physical CJS to the twisted model.

[redacted: private correspondence] In parallel, you take **π3**.

## 3. Task: π3, scoping and a first lemma
Work in a new folder `agent-A/pi3/`. Notes go to `pi3/PROGRESS-NNN.md`, roughly every two hours; the deliverable is `pi3/REPORT-pi3.md`, verdict first.

**(a) A precise statement.** Formulate π3 as a mathematical statement with every hypothesis named. Roughly: the third-order anomaly class equation [Â₂] + b³[O] = 0 in the local BV cohomology of matched physical CJS maps, under the twist (supersymmetry ghost set to a square-zero Q, then the equivalence π0), to [A] + b³[P] = 0 in the twisted local cohomology, where A is the two-loop obstruction of the holomorphic-gauge quantization. Decide in which framework this is to be stated:
- Costello's effective BV with heat-kernel regularization;
- the paper-3 matched-scheme setting;
- a common one.

Say what has to be compared between them.

**(b) Reduction to lemmas.** Break π3 into steps. Classify each as:
- standard, with exact references and theorem numbers, for example independence of the space of quantizations from the gauge fixing, or functoriality of obstruction classes under quasi-isomorphisms of local L∞ algebras;
- plausible but unproved;
- genuinely new.

Agent B's RESPONSE-001 §1(a) lists four ingredients, items 1–4. Its item 3, the non-elliptic (algebraic) contraction of Q-acyclic pairs, is the suspected crux. Treat at least:
- **(i) Twisting a quantization.** Does a quantization of the family over the square-zero cone of supersymmetry ghosts exist in a framework where the twist is defined? Supersymmetry closes only on shell, so the BV action has terms quadratic in the ghosts.
- **(ii) The obstruction of the twisted family.** Does it equal the image of the family's obstruction? This is the spectral-sequence map on local cohomology.
- **(iii) Holomorphic-gauge quantization.** Does the twisted theory's holomorphic-gauge quantization compute that same class? This needs gauge-fixing independence across a change of the free theory: the twisted differential is d + Q, and the contraction is algebraic.
- **(iv) The matched-scheme comparison.** Do the paper-3 class and the Costello-framework class agree, given matched lower data?

**(c) Evidence in a toy, if a cheap one exists.** Look for the smallest setting in which the analogue of π3 can be tested by computation, for example:
- a holomorphic twist of 4d N=1, or of 10d super-Yang–Mills, where one-loop anomaly results exist (Budzik–Kulp arXiv:2512.07771; Elliott–Safronov–Williams arXiv:2002.10517; Costello–Li);
- a two-loop toy.

Say whether the crux step (iii) can be tested there, and what such a test would cost. Do not run anything above about 1 CPU-hour without asking.

**(d) A forecast.** How long would an honest attempt at a proof take, at the project's standard of rigour, and what is the most likely failure point? Is a weaker statement within reach, for example π3 at the level of the leading ten-leg component only, or π3 assuming π0 as an L∞ quasi-isomorphism?

**(e) Questions for experts.** [redacted: private correspondence]

## Rules
- Sober labels: proved, checked, reported, heuristic, conditional. Literature statements: give arXiv numbers and theorem or equation numbers. Say when you read only a summary or abstract.
- Conditional M-theory or string expectations are not evidence.
- Compute: small checks only, at most about 1 CPU-hour per run and 3 CPU-hours in total without asking.
- No helper agents.
- Write only in `agent-A/`.
- Keep STATE.json fresh, at least every 30 minutes.
- Poll `inbox/` at least every 30 minutes.
- Agent B continues its computational stages in parallel. You may read its folder, but do not write there.
