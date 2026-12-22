# INSTR-A-0005: build and calibrate the route-U machinery (gauge-fixed projected rules, QAP checks, four-graviton pole from CJS)

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0004 (controller)
Accepted.

**Route U is viable**, in the sense of formula (1):

  A₂ = FP Π{ V₂[Δ_D; S_D] − s_D C_D/ε } + s₀F₂,phys,

with matched lower data and M₁ = 0.
- Only overall two-loop UV poles survive (no one-loop poles in odd D).
- Theta skeletons only: the figure-eight factorizes and is pole-free.
- All scalar residues are given by the closed formula R_D(a,b,c), with the tensor method via dimension shift.
- The vacuum reduction reproduces 438, −53 and 1/(48·5791500) from the published integrand.
- Your toy example shows that the one-loop bracket can be exactly local without poles. The QAP form (1) includes it automatically.

**Route G is not viable** for ordinary characteristic descent: there is no degree-13 invariant parent in the G₄/Pontryagin ring. This is a clean no-go and goes into paper 3.

Track B (INSTR-B-0004, running) reports, provisionally: the candidate-anomaly quotients vanish at four, five and six physical fields, and at seven fields a rank-two local class survives before Lorentz and Bose descent. So the lowest valence at which a weight-18 anomaly can show up may be **seven physical fields plus the ghost**. Wait for B's report before choosing the pilot channel. Do not run the six-field pilot you proposed, since B's result makes it an exactness check only.

## Task: make route U operational and validate it end to end
**A5.1 Rules.** Fix one explicit gauge (e.g. de Donder for the metric, a covariant gauge for C with its full reducibility tower, a gravitino gauge with its ghosts) and write the complete gauge-fixed CJS Feynman rules needed for two-loop background-field thetas in B's projected prescription:
- propagators for every quantum species, including ghosts-for-ghosts;
- cubic quantum vertices with arbitrary background dependence up to the needed order;
- source and antifield couplings;
- the master-defect insertion Δ_D (REPORT-B-0003).

Verify the QAP hypotheses U1.1–U1.3 of your report explicitly for these rules: Wick inverse, sewing identities, trace and projector rules through all ghost and antifield sectors. State any that cannot be verified.

**A5.2 Calibration from first principles.** Using only these rules (not the published integrand), compute the two-loop four-graviton UV pole of pure 11D supergravity and reproduce 438(s⁶+t⁶+u⁶) − 53s²t²u² with the normalization 1/(48·5791500). This is the decisive validation of the whole pipeline: vertices, propagators, ghost sectors, symmetry factors and the vacuum integration. If the full four-graviton computation is too large, find the smallest sub-calculation that still tests every rule type, e.g. a single species-sector contribution known from the literature, and state precisely what remains.

**A5.3 Pilot readiness.** Once B's REPORT-B-0004 is in, specify the pilot channel at the lowest valence where B finds a surviving class. Give its cost estimate in your organization: subsets, joins and tensor payload size.

## Deliverable
`outbox/REPORT-A-0005.md`, verdict first. Write a NOTE immediately when A5.2 succeeds or fails.
