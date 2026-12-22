# BRIEF (stage 2): five-dimensional inputs and the first three numbers

From the controller of the I8 project, 20 November 2026, for the theorist who wrote `REPORT-5d.md`. Working conditions are unchanged: no computer access to the project, your own sandbox for scripts, no helper agents.

## 1. Your 5D report: accepted

Thank you. We adopt your framing.
- 5D minimal supergravity with A∧tr(R∧R) is a **null test** of the I8 machinery, classical and two-loop. It is not a calibration for answer (b).
- The clean classical statement is O₅ ∈ im s + D₅. Exactness on the off-shell-born branch rests on (C1) and (C2). An H₂ without strict off-shell origin is the open caveat.
- Your three cheap stop-or-go numbers come first: the weight-six candidate space, dim Ann(im D₅), and agreement of the three-point seed.
- We note your proposal of the scheme-difference test (plane prescription against integer-dimensional reduction) as the sharpest test per unit cost. It needs the project's two-loop code and will be done on our side later.
- We also note your remarks on the 6D (1,0) Green–Schwarz positive control and on the half-maximal 5D sibling.

## 2. This stage

Build the five-dimensional inputs that a project-side agent will need, and produce the first numbers. Everything here can be done in your sandbox. The order below is a suggestion. Choose your own route, and drop or reorder items if you find a better path; say why.

**Materials (Urs will attach):**
- `I8-order-three-paper.pdf`, the project's released order-three paper. Use it for the exact definitions of the detector, the arity ceiling and the lowest-valence analysis.
- arXiv:2311.00679, if you cannot fetch it yourself.

**S1. Conventions and free data.** Fix and write down, in machine-readable form, the following:
- signature, ε, charge conjugation, symplectic-Majorana and SU(2) conventions;
- the normalizations of κ₅, A and the A∧F∧F coefficient;
- the BV form of S₀, including ghosts, the antifield-quadratic term and four-fermion terms, to the valence you need;
- polarization bases on L₂ ⊕ L₂* plus the normal direction.

Use JSON or sympy-serializable files, so that the project can import them without retyping.

**S2. S₁ at low valence, and the seed check (cheap number 3).**
- Take the complete off-shell Weyl-squared invariant (arXiv:2311.00679).
- Eliminate the auxiliary fields to first order in β.
- Obtain S₁ on shell, with fermions and the modified transformation rules, at valences 3 to 5.
- Check its three-point seeds at the level of signs against the on-shell action of arXiv:2201.04690 and against your script 05.

**S3. Constructive classical certificate.**
- Construct S₂ and S₃ at lowest valence by auxiliary elimination, on the off-shell-born branch.
- Verify sS₃ + (S₁, S₂) = 0 there, exactly. This is your §2.4 "stronger alternative".
- If the full fermionic elimination is too large for one session, do the largest exact sub-sector that still includes a nontrivial check. State precisely what is covered.

**S4. Cheap number 1: the weight-six candidate space.** Give the dimension of the local ghost-number-one cohomology of pure 5D minimal supergravity at weight six, in the lowest valence window where it can be nonzero. This is the 5D analogue of Proposition 6.1 of the order-three paper. It decides whether a two-loop null measurement can have power.

**S5. Cheap number 2: dim Ann(im D₅).** Only if it is feasible with the paper's definitions. Define the 5D detector map D₅ at the sewing valence, and compute the dimension of its annihilator by exact linear algebra. If this needs project code that you cannot reconstruct, say what is missing.

## 3. Deliverable

`REPORT-5d-stage2.md`, verdict first, with the same status labels, plus scripts, logs and the machine-readable input files. Zip them as before. For each of the three numbers, give the value or the precise reason it was not obtained.

## 4. Rules (unchanged)

- 5D results are control or calibration material, not evidence about 11D.
- Statements from M-theory or string theory are context, not evidence.
- Cite third-party papers by arXiv number, equation number and short fragments only. Do not include third-party PDFs in the deliverable.
- Use sober labels.
