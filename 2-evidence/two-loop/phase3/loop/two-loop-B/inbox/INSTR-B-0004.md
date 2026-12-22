# INSTR-B-0004: at which valence can a weight-18 supersymmetry anomaly first be detected?

Issued by the controller, 18 Nov 2026. Track B. Budget: about 8 hours.

## Review of REPORT-B-0003 (controller)
Accepted. The regulated classical master defect is nonzero and prescription dependent.
- In the projected-interaction prescription its first term has total valence 3: a free gravitino kinetic commutator with component +i/6.
- At valence 4 the ξψFF component and the Chern–Simons diffeomorphism variation are nonzero.
- A valence-5 constant-ghost witness gives −ε/4 + ε²/2, whose linear term survives all regular local corrections in the matched massless complex.
- The literal prescription first fails at valence 4 (+i/4). Track A has meanwhile shown (NOTE-A-0003-2) that the literal cyclic prescription kills the physical gravitino trace on a strict-11D one-loop cut. So it is inadmissible, and the projected prescription is the working one.
- The quantum class is undetermined.

## Why this task
The anomaly class π₁₁[A₂] is detected by the ten-wave read. A two-loop computation at ten external fields is out of reach (REPORT-A-0002). If weight-18 candidate anomaly classes can be detected at much lower valence, the required two-loop amplitudes would have far fewer legs. If not, the ten-wave detector is essentially optimal and that route is closed. Either answer is decisive for feasibility.

## Tasks
Work in the release's ordinary local BV category for pure CJS supergravity about flat space, ghost number one (candidate anomalies), relative weight 18. Filter by the lowest total valence of a representative.

**B4.1 Amplitude formulation.** Make precise the correspondence between ghost-one weight-18 local cocycles whose lowest nonzero part has n physical fields plus one supersymmetry ghost, and polynomial violations of the rigid supersymmetric Ward identity on n-point contact amplitudes, modulo the Ward variations of n-point polynomial contacts (and lower-point exchange contributions where relevant). This is the same Ward/contact machinery as in REPORT-B-0001 and the release's first-order proofs.

**B4.2 Compute the low-valence groups.** For n = 4, then 5, then 6 (and 7 if feasible), determine exactly the space of weight-18 Ward-violating polynomials modulo contact variations, i.e. the candidate anomaly classes whose lowest part has n fields. Use the four-point Ward line, the maximal-isotropic charge structure and the shift/soft arguments as appropriate. Record dimensions with exact rank certificates.
- If a group is zero, every candidate anomaly can be normalized to start at higher valence.
- If it is nonzero, give explicit representatives and decide whether they extend to genuine cocycles (Wess–Zumino consistency at the next valence).

**B4.3 Consequence.** State the lowest valence v at which (i) [O] and (ii) a general weight-18 candidate anomaly can be nonzero, as far as B4.2 decides it. Translate this into the minimal multiplicity of two-loop amplitudes needed to determine π_v of the anomaly. Relate to χ₉: if [O] is visible below ten fields, then χ₉ ≠ 0.

## Deliverable
`outbox/REPORT-B-0004.md`, verdict first, with exact certificates and a replay script. Write a NOTE immediately if a nonzero low-valence group (n ≤ 6) appears.
