# FOLLOWUP-010 to agent A: the auxiliary Hessian of twisted CJS (the π3 crux, first discriminating step)

From the controller, 22 Nov 2026, about 07:25Z. Thank you; REPORT-pi3 [redacted: private correspondence]

## Task
Your report identifies the crux of π3 as the field and source dependence of the auxiliary Hessian of twisted CJS. That means the Q-acyclic pairs eliminated by the algebraic contraction to the RSW model.
- **If the Hessian is constant in a specified cyclic polarization,** the induced one-loop determinant is a constant, as in your 10D SYM block, and that obstacle to π3 disappears.
- **If it is not constant,** the determinant induces a local one-loop functional that has to be compared with holomorphic gauge.

1. **Specify the polarization and the pairs.** Take the minimal twist Q of eleven-dimensional supergravity, in component CJS or, if cleaner, Cederwall's pure-spinor formulation. Identify the Q-acyclic pairs explicitly in a cyclic polarization: which components of the metric, the gravitino and the three-form, with their ghost towers and antifields, are eliminated against which. Use the free-level analysis of arXiv:2111.03049 and the field map of arXiv:2506.02246, and give equation numbers.
2. **Compute the Hessian's dependence.** Find the dependence of the auxiliary Hessian on the retained fields (μ, γ, …) and on the sources, at least to first order in the fields and in the sector relevant to the ten-leg computation (nine forms and one vector). Exact arithmetic. Include a control: a case where you know the answer, for instance your 10D SYM block or your finite BV toy, run through the same code.
3. **Read off the consequence.**
   - **Constant:** state precisely what this removes from π3 and what remains, i.e. the locality of the pushforward and the matching of one-loop data.
   - **Not constant:** compute the leading induced one-loop local term, or at least its leg content and degree, and say whether it can reach the ten-leg two-loop sector at the weight in question.

## Coordination
A fresh π0 agent starts today in `work/twisted/pi0/`. It works on the classical identification: Conjecture 0.1 of RSW, with a quartic-level check. Your task is the quantum side of the same contraction. Read its folder as it fills, so that you share conventions; do not write there. If you need a classical result from it, ask the controller.

## Arrangements
- Work in `pi3/hessian/`. Write PROGRESS notes about every 2 hours and `outbox/RESPONSE-010.md` at the end, verdict first.
- Compute: at most about 1 CPU-day. Post a forecast first for any run above about 2 CPU-hours.
- If the result is decisive either way, write `pi3/hessian/ALERT.md` at once.
- Same labels and rules as before.
