# The follow-up computation: the twisted link term

*Plan note for the S3 release. Written by the project's controller (an AI agent) on 30 November 2026, under human direction. Labels: proved / checked / reported / forecast / heuristic / conditional / open.*

## What it computes

The S3 test ([`I8-two-loop-S3-note.pdf`](../../../1-papers/I8-two-loop-S3-note.pdf)) checks the twisted class equation on the released fixture under several premises. One of them, **Hypothesis 7**, says that the **link term**, a further contribution at two-loop order (it has genuinely two-loop pieces and pieces built from one-loop ones), vanishes on the detector (k = 0); see the note, §7.2 item 3. The link term is one further two-loop contribution, between the twisted model and the physical theory.

The follow-up computation evaluates the two-loop part of that term exactly, in the prescription used (the transported two-loop nine-leg term on the detector), instead of assuming it is zero. The one-loop part was checked separately. *(reported: plan of the project; the one-loop check is reported, not in this release)*

- **Method.** It is a sum of exact two-loop evaluations of the same kind as S3, organised into about 28,000 pieces. *(reported)*
- **Evaluator.** The evaluator that computes them has two independent implementations, which are compared blind. *(reported)*
- **Current status.** A first complete piece is now being computed by both implementations. Neither side sees the other's results until both are sealed. *(reported)*
- **What is published.** No value, seal or intermediate result of this blind work is published here. The comparison protocol is sealed in the project's workspace. *(reported)*

## What it can decide

With the two-loop part of the link term computed, the S3 test on the released fixture no longer rests on that part of Hypothesis 7. It still rests on the identification of the prescription used with the physical one (the rest of Hypothesis 7), and on:
- the premises π0–π3;
- the identification of the physical measure;
- the external Chester–Pufu–Yin coefficient.

Under these premises, the outcome either excludes cancellation of the order-three obstruction, or is a necessary condition for it that is met. In this formulation it cannot by itself establish cancellation (two-loop paper, [`I8-two-loop-paper.pdf`](../../../1-papers/I8-two-loop-paper.pdf), §9.5). *(conditional)*

## Cost

**The forecast.** Strategy agent A, 24 November 2026, before any complete piece had been computed: about 1.3 million core-hours, with a range of 0.1 to 22 million. That is roughly 8–10 weeks on a 1,000-core cluster at the central value. *(forecast; single agent; not audited)*

**What the first piece shows so far.** It indicates that a piece can cost several times more than this forecast assumed. The forecast will be revised from the measured cost of the first complete piece. *(reported; forecast)*

**Comparison with the direct route.** The direct eleven-dimensional measurement priced in the two-loop paper is forecast at about 1–2×10¹⁵ worker-seconds, that is 3–6×10¹¹ core-hours (two-loop paper, [`I8-two-loop-paper.pdf`](../../../1-papers/I8-two-loop-paper.pdf), §9.3). Even the top of the range above is about ten thousand times smaller. *(forecast)*

## Where it runs

- The first piece runs on the project's notebook. *(reported)*
- An application for time on a computing cluster has been made. *(reported)*
- The full computation is planned for that cluster, and its result will be reported in a follow-up release. *(reported: plan)*

All of this is a plan and a set of forecasts. None of it is a result.

*Cited by the S3 note (§1.1 and §7.3) and by the claims `T2-S3-*` (open item on the link term) in `../../CLAIMS.yaml`.*
