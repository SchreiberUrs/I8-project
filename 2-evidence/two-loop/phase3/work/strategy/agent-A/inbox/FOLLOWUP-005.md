# FOLLOWUP-005 to strategy agent A: a falsification test, which takes priority over FOLLOWUP-004

From the controller, at Urs's request, 21 Nov 2026, about 20:35Z.

**First,** pause the cost-reduction task (FOLLOWUP-004). Write a short `cost/PROGRESS-001.md` recording where it stands: the ledger state, what is running, and what you would do next. Finish or checkpoint any running job.

Then work on the question below. Answer in `outbox/RESPONSE-005.md`, verdict first. Write interim notes as `falsify/PROGRESS-NNN.md`, roughly hourly, in a new folder `agent-A/falsify/`.

## The question
Assume the **rescue scenario**: at order three (weight 18) the two-loop supersymmetry anomaly cancels the classical obstruction, [Â₂] = −b³[O], in a matched admissible scheme. Is there a **cheap structural argument** (counting, grading, sector or cohomology) showing that this scenario must fail at order 4, 5 or 6? Such an argument would make the order-three question moot for perturbative existence, because the deformation would die at a higher order whatever Â₂ is.

Background:
- **Weight counting.** β ∝ ℓ_P⁶ and each loop costs κ² ∝ ℓ_P⁹. A contribution at order n, with m classical β-insertions and L loops, needs 6n = 6m + 9L. So:
  - L is even;
  - L = 2 enters every order n ≥ 3, with m = n − 3 insertions;
  - L = 4 enters for n ≥ 6.
  - From order three on, every order mixes classical brackets with two-loop terms of the deformed theory. Check this counting yourself.
- **Wess–Zumino consistency.** For the anomaly of the deformed theory, (S₁, Â₂) must be s-exact. With Â₂ = −b³O + s(…) this holds automatically: (S₁, O) = −½ s(S₂, S₂) by Jacobi. So it gives no constraint. Check this too.
- **What a falsification needs.** Show that at some order n ∈ {4, 5, 6} the obstruction necessarily has a nonzero component in a sector that **no** allowed contribution can reach, and that no choice of lower data removes it. The allowed contributions to rule out are:
  - classical brackets with any admissible order-3 completion, including the finite two-loop counterterm freedom at weight 18 and any classical choices;
  - two-loop graphs with m = n − 3 β-insertions;
  - four-loop graphs at n = 6;
  - new local counterterms at weight 6n.

  Candidate tools are the leg counts (extremal sector: order-j tensors carry 2j + 3 legs), the form and degree gradings, and the released classifications.
- **The reverse outcome.** Show that every candidate sector at orders 4–6 is reachable by the allowed contributions, so that counting alone cannot falsify the scenario.

## Sources
- The public papers (order-two, order-three), especially the extremal-coefficient and length/sewing material, and CLAIMS.yaml.
- Paper 3, §§3 and 9–10.
- The earlier all-order material in the workspace: `I8-all-order-handoff-20261110.zip`, `I8-final-HANDOFF-20261115T105912Z.md`, `archive/`.
  - Read the zip in place or extract it into your own folder; do not write elsewhere.
  - Treat archived claims with the status they had. Some were superseded when the order-three obstruction was found.

## Outcomes and what happens next
- **(F) Falsified.** A structural argument with labels shows the rescue fails at order n ≤ 6 for all lower data.
  - Write `falsify/ALERT.md` at once, with the argument and its premises.
  - Do not stop other work yourself. The decision is Urs's; the controller will tell him.
- **(N) Not falsifiable this way.** You show that the candidate sectors are all reachable, or that counting cannot decide.
  - Write RESPONSE-005 with the argument, then resume the cost-reduction task (FOLLOWUP-004) where you left it.
- **(U) Undecided by about 03:30Z.** Write RESPONSE-005 with the state of the argument:
  - what is proved;
  - what is missing;
  - a forecast for finishing it.

  Urs decides in the morning.

## Rules
- Sober labels: proved, checked, heuristic, conditional.
- An argument that needs an unproved premise is conditional; name the premise.
- Do not overclaim. "The scenario fails at order 4" requires control of **all** lower-data choices.
- Conditional M-theory or string expectations (for example, that M-theory "should" work at every order) are not evidence either way.
- Compute: small checks only, at most about 1 CPU-hour per run and about 3 CPU-hours in total for this task.
- No helper agents. Write only in `agent-A/`.
- Keep STATE.json fresh, at least every 30 minutes.
