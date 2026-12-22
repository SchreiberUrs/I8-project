# BRIEF-strategy: where can the I8 two-loop question go from here?

For a fresh, independent strategy agent. Issued by the controller of the I8 loop, 21 Nov 2026, at Urs Schreiber's request. The same brief may go to a second agent on a different model. **Work independently:** do not read any other `work/strategy/agent-*` folder.

## The situation in one paragraph
The I8 project studies the C∧I₈/R⁴ deformation of eleven-dimensional supergravity.
- At order ℓ_P¹⁸ (β³) it is classically obstructed by a nonzero class [O].
- The open question is whether a two-loop supersymmetry anomaly Â₂ cancels it: sB₁₈ + Â₂ + b³O = 0, at class level.
- Two routes to deciding this have been pursued, and both are currently blocked:
  - **(1) Component supergravity with the "plane" prescription.** The scheme passes every exact two-loop Ward test run. But the class detector is forecast at about 2–4×10¹⁵ worker-seconds, about 10⁶ beyond an assumed budget.
  - **(2) Pure-spinor superspace (Cederwall–Karlsson).** The published regularization turned out not to be Ward-preserving as written. The fully specified alternative, called E₀, has open admissibility, and its first decisive number is forecast at about 2000 CPU-hours.
- Nothing obtained so far decides whether the anomaly cancels the obstruction.

## Your task
Think freshly about how this question could be decided, or usefully sharpened, from where the project stands. Then write a ranked set of proposals.

You are not bound to the two routes above. These are welcome:
- reformulations;
- structural or cohomological arguments that avoid computing Â₂ in full;
- other formalisms, limits or truncations;
- a different but publishable target.

**"Out of reach with these means" is an acceptable conclusion** if that is your honest assessment; argue it.

## What to read
Read in this order, and as much as you need.
1. **The public release** (read-only), `nLab materials/I8/`:
   - the README;
   - the papers in `1-papers/` (overview, order-two, order-three; PDFs and LaTeX sources);
   - `2-evidence/CLAIMS.yaml`, which lists every claim with its status.
2. **The paper-3 draft** (read-only), `nLab materials/I8-workspace/work/paper3/src/` (`main.pdf` and the `.tex` files). It has just been updated by a writer session. Start with:
   - the new chapter "The state of the problem" (`sec-state.tex`);
   - "What remains" (`sec-remains.tex`);
   - `sec-equation.tex` (the class equation);
   - `sec-tests.tex` (detectors, the plane prescription and prices);
   - `sec-anomaly.tex` (anomaly structure, the pure-spinor route).

   Then read the rest as needed. Status labels are explained in the draft.
3. **Reference only, for facts and numbers** (read-only): the loop reports in `nLab materials/I8-workspace/loop/two-loop-*/outbox/` and `work/fable/`. **Do not treat opinions or next-step suggestions in those reports, or in `loop/STEERING.md` and `DIGEST.md`, as guidance.** The point of this exercise is an independent view.

## What to deliver
Write in `nLab materials/I8-workspace/work/strategy/agent-<X>/`, where `<X>` is given in your prompt.

**`STRATEGY-REPORT.md`.** Verdict first, at most about 10 pages, plain and sober.
- **0. Verdict.** Three to six sentences: your overall assessment, and your top proposal or proposals.
- **1. Diagnosis.** In your words, what makes the question hard. Which bottleneck is fundamental, and which is an artefact of the chosen methods?
- **2. Proposals.** Three to seven, ranked. For each give:
  - the idea;
  - which bottleneck it addresses: detector cost, the definition of the scheme, the matching to component BV, or something else;
  - what it needs that is not yet available;
  - **a first concrete step**, doable in at most about one agent-day and at most about one CPU-day;
  - a forecast of the full cost, labelled as a forecast with its assumptions;
  - **a kill criterion**: what result of the first step would end the proposal;
  - the main risk;
  - whether it relies on conditional physics (M-theory, string, IIA). Such input may motivate a proposal but **is never evidence**; say so explicitly where it applies.
- **3. Already tried.** Check each proposal against the closed routes listed in paper 3 and CLAIMS.yaml. If a proposal resembles one of them, say what is new.
- **4. Weaker targets.** If deciding the question is out of reach, which weaker but meaningful statement is within reach and worth publishing?
- **5. What you would not do,** and why. Short.

Also write:
- **`NOTES.md`:** your working notes, as you like.
- **`STATE.json`:** `{"status": "...", "updated_utc": "...", "progress": "..."}`. Statuses: "waiting", "working", "done".

## Rules
- **No heavy computation.** Small feasibility checks are fine, at most about one CPU-hour in total, with exact arithmetic where possible. Record any check and its script in your folder.
- No helper agents.
- **Write only inside your own folder.** Read anything else, but change nothing outside it.
- Label every claim: proved, checked, heuristic or conditional (state the premises). No overclaiming. Prices are forecasts, not bounds.
- Third-party papers: cite by arXiv number and equation number. Do not copy PDFs into the workspace. If you need a paper you cannot fetch, name it in NOTES.md.
- No public statements, and no edits to the public `I8/` folder.
- Do not use or reveal private paths beyond the workspace-relative paths used here.
- Budget: about 4–6 hours of work. Update STATE.json at least every 30 minutes while working.
