# Brief: draft paper 3 of the I8 project (two-loop question)

Written by Claude, 19 Nov 2026, for a fresh writing agent. You join a research project led by Urs (Urs Schreiber) on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). Your task is to **write a careful first draft** of the project's third paper, which reports the investigation of whether a two-loop supersymmetry anomaly of pure 11D supergravity can cancel the classical order-three obstruction.

## Ground rules on content (important)
- **Sober and exact status.** Every result carries its status: released and audited; independently audited (name the audit); a loop result checked by the other track; single-agent and unaudited; or conditional on stated physical premises. Never write "derived" or "shown" for something unaudited; say "the computation in [evidence] gives …, not yet independently audited". No overclaims; record negative results.
- **The M-theory argument is a conditional, falsifiable prediction, never evidence.** Under its listed assumptions it implies [Â₂] = −b³[O]. The same applies to the circle/IIA compactification predictions. The audit judged them a **gap** for the actual class, because they import part of the M-theory/IIA dictionary.
- **No result is claimed about full cancellation or its exclusion.** The decisive eleven-dimensional measurement was constructed exactly but priced out of reach (REPORT-A-0012). A bounded shortcut attempt (INSTR-A-0013) is running; leave a clearly marked placeholder section for its outcome.
- The tower of higher-curvature corrections: cite the literature as a list (overview §3 "Relation to the existing literature", same 12 references) and do not single out any paper.

## Sources (all read-only)
- Outline: `I8-workspace/work/paper3/OUTLINE-paper3.md` (structure, status tags, abstract sketch). Follow it, improving where useful.
- Released context: `I8/1-papers/` (overview, order-two and order-three papers, with LaTeX sources in `src/` for style and macros); `I8/2-evidence/CLAIMS.yaml`; `I8/2-evidence/two-loop/` (Stage 1, Gate A2, CHI9, CHI9-SEVEN, LIT-PHASE2).
- The supervised loop: `I8-workspace/loop/STEERING.md` (decision log, §6 onward, the chronological record), `DIGEST.md`; all reports `two-loop-A/outbox/REPORT-A-0001…0012` and `two-loop-B/outbox/REPORT-B-0001…0008`, plus notes where needed. B-0009 (absolute nine-plane test) is still running; leave a placeholder.
- Strategy and audits:
  - `work/two-loop-strategy/TWO-LOOP-STRATEGY.md` and `TWO-LOOP-PROOFS.md`;
  - `work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md`; **use its "Judgment for a paper" section as the binding guide** for what is proved, what is conditional and what to withhold;
  - `work/six-particle-check/SIX-PARTICLE-CHECK.md` and `FOLLOWUP-NORMALIZATION.md` (pass; normalization 3/16384 confirmed).

## Deliverable
- `work/paper3/src/main.tex` (+ `references.bib`), compiling to `main.pdf`, about 30–45 pages. Style: like the order-two/order-three papers, in plain mathematical prose.
- Precise theorem statements with hypotheses. Each proof is either given in sketch with a pointer to the evidence file, or cited.
- A "Status of the results" table near the start.
- A provenance section modelled on the released papers.
- `work/paper3/CLAIMS-additions.yaml`: proposed new claim-index entries in the format of `I8/2-evidence/CLAIMS.yaml`, with the status vocabulary used there.
- `work/paper3/NOTES-for-Urs.md`: open decisions, places where the sources disagree or are unclear, and which results need an independent audit before release.

## Rules
- Work only in `I8-workspace/work/paper3/`. Everything else is read-only; never write to `loop/` or the public `I8/`.
- No third-party PDFs in the deliverable (cite by arXiv number).
- At most one heavy process (other agents share this computer). No helper agents.
- Handoffs with a short "Strategy reflection" every 2 hours. Budget about 8 hours; continue without waiting.
