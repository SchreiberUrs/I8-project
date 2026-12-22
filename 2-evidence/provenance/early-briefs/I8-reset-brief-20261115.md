# I8 all-order project: reset brief for a fresh agent

Prepared 15 November 2026 from an outside review of the project, for a new agent picking up the work. Read this before doing anything else.

## 1. Objective (unchanged)

Prove formal existence of the I8 deformation of eleven-dimensional supergravity / superspace to all orders in the deformation parameter, starting from the audited order-two lift. In master-equation notation S(t) = S0 + sum t^n Sn: for each n >= 2 find a local primitive Sn of -1/2 sum_{i+j=n} {Si,Sj} for the differential induced by S0, with stationary comparison and natural superspace lift, as one compatible sequence of choices. Keep the seed coefficient c symbolic. Use the M-theory ratio 3/10 only as an independent check.

## 2. Why this is a reset, not a continuation

The previous run (output/run-20261113T144115Z, about 500 records in 44 hours) produced many careful local certificates. A review found four structural problems:

1. **It left the governing proof architecture.** The v5 strategy reduces all orders to five items (section 4 below). Its main open item, the multiplicity lemma for seven or more points, is not mentioned anywhere in the Nov 11 to 15 records. As far as the record shows, none of the five items changed status during the run.
2. **Uniformity only one step in N at a time.** The stationary comparison was closed for N >= 6n-6, then N = 6n-7, then partly N = 6n-8. Each step took about half a day, with exceptional small-N cases (N = 16, 17) handled by mod-p ranks. Nothing in the record suggests this descent stops after a fixed number of steps, so it cannot reach all orders.
3. **Repeated ansatz no-gos.** Whole families of local repairs were excluded over Q (the 7870- and 29270-source catalogues, the 452-word constant repair, the repeated-edge cofactor family, all 5134 two-incidence words). Each time a somewhat larger family was tried, and no one asked what the no-gos mean.
4. **Conditional results piling up.** Most results hold "under the lower-tree, Ward, stationary/geometric imports," and those premises are not discharged. About 96 correction, supersession or reopening entries appeared in two days.

More compute does not fix these. The work must again be organized around the items the theorem depends on.

## 3. Locations and reading list

- **Backed-up project folder (Dropbox):** `<home>\Dropbox\nLab materials\I8`. It holds the three archives (`I8-all-order-handoff-20261110.zip`, `I8-add-on-handoff-20261113.zip`, `I8-computational-add-on-20261115T111059Z.zip`), the previous agent's final handoff `I8-final-HANDOFF-20261115T105912Z.md`, and this brief.
- **Reference copy of the old tree:** `<local Codex workspace>/I8r13`, plus the previous session's outputs under `<local Codex workspace>/2026-11-13\attached-now-the-replies-by-all\outputs` (the `$P`, `$R` and `$O` paths in the final handoff). Treat both as **read-only**.
- **New working directory:** create a fresh, lean directory, for example `<local Codex workspace>/I8-allorder`, and write all new work there. Disk space on this machine is tight. **Do not run a full restore** of the archives (with baselines it needs well over 20 GB). If an old result is needed and is not in I8r13, extract only the specific files via `MANIFEST.json` in the 2026-11-15 add-on.
- **Collaboration folder:** `I8/collab`. See section 8.

Read, in this order:

1. `I8-final-HANDOFF-20261115T105912Z.md` in the Dropbox I8 folder. Use it as an inventory of results, hypotheses and exclusions, not as a plan. Its section 2 (imported hypotheses) is the starting point for HYPOTHESES.md.
2. `START-HERE.md` at the project root, for the theorem and the conventions.
3. `strategy/i8-all-orders-v5/handover-note.pdf` and `coordinator-checklist.pdf`.
4. `strategy/i8-all-orders-v5/I8-all-orders-strategies-and-evidence.md`, sections 1, 3, 4 (especially 4.4 to 4.6), 7 and 8.
5. `strategy/i8-all-orders-v5/supporting/supporting-computations.pdf` section 1, and `supporting2/addendum-decomposition.pdf` sections 1, 2, 3 and 8.
6. `audit/ORDER-TWO.md`, which sets the order-two hypotheses.

Do **not** read through the roughly 1000 timestamped notes in `research/outputs/` and `output/`. Consult them only when a specific result is needed, and cite them by file.

## 4. Governing architecture (v5 theorem schema)

All-order existence follows from:

- **(A) Proposition D:** D-type data never obstruct (Bockstein criterion, product rule, division-free closed extension of Q_top images).
- **(B) Proposition B, global form:** the four-point threshold. Every four-point seed at order n >= 3 is D-type.
- **(C) Multiplicity lemma:** for m >= 7 points, the specific F-tree sources (trees of R^4 and D^6R^4 vertices with classical legs) are exact in the m-point canonical complex.
- **(D) Six-point tests** [X] = [Y] = 0. Passed at chart level, conditional on the order-3 residue structure (checklist items 1 and 2) and the transport property (item 8). Gluing to a global natural primitive remains.
- **(E) Order-independent superspace pipeline:** the first-order pipeline over K[beta]/(beta^{n+1}), with the ordinary-to-natural lift at each multiplicity.

Every piece of work must advance one of A to E, or test the architecture itself (Phase 3).

## 5. Work plan, in priority order

### Phase 0: status table and hypothesis ledger (at most half a day)

Write `collab/STATUS.md` with one row per item A to E: proved / conditional (on exactly which named hypotheses) / open, with file citations. Write `collab/HYPOTHESES.md` listing every imported hypothesis in use (lower-tree, Ward, stationary/geometric comparison, coefficient extension, residue structure, transport property, ...): its precise statement, where it is used, and whether any proof or partial proof exists. Check whether coordinator-checklist items 1, 2 and 8 have been confirmed anywhere. If not, they are cheap and come first in Phase 1.

Deliver both files and a five-line summary to the user before continuing.

### Phase 1: multiplicity lemma at seven points, order two (main priority)

This also closes the order-2 field-degree >= 7 gap. Follow v5 section 4.5:

1. Express the order-2 seven-point residues in the canonical chart: the 3|4 channels (K_L tensor the five-point R^4 amplitude) and the 2|5 channels (classical vertex tensor the six-point order-2 amplitude).
2. Reduce them modulo images with the tools valid at every multiplicity: the Bockstein criterion, the product rule, the annihilation lemma (x_j c_a, q(v_j) c_a and B(v_i,v_j) c_a are null-homotopic), Lambda^7 decomposability, and propagation of decomposability through closed spectators.
3. Test the version-3 conjecture: modulo images, the residues are sums of (positive-degree invariant) x (decomposable). Isolate exactly what survives.
4. Compute directly only what survives. Do not brute-force the three-side-flavour image test (about 2.5e7 weight-zero monomials). Allow for sum-over-channel cancellations, as at order 2 (v5 section 7, item 4).

### Phase 2: the mechanism, uniformly in multiplicity

Look for a conceptual reason for the decomposability of K1K2 (v5 suggests triality) and extend it to products of several K's. The goal is a lemma that settles (C) at every multiplicity and order at once, not one multiplicity at a time.

### Phase 3: order three as a test of the architecture

**Amendment (15 Nov, 12:01 UTC; see the review in collab/reviews/).** The earlier text called this a finite test over six, seven and eight points. That is wrong: classical legs can be attached without limit, so F-tree sources occur at every multiplicity m >= 7 at each order. A complete order-three test needs a version of the multiplicity lemma (C) that holds for every m.

Use order three as the first order at which the whole architecture must work. Inventory the existing order-three results (Nov 7 to 9 records; review item R2), close the finite pieces that remain at m = 6, 7, 8 as diagnostics, and check any candidate uniform-in-m argument from Phases 1 and 2 against them. If a diagnostic fails, report that before anything else.

### Phase 4 (lower priority, can run in parallel): formalization

Global and covariant forms of Propositions B and D (A, B). The order-independent superspace pipeline (E): flatness, strict KT, flux descent, finite realization and the ideal lemma over K[beta]/(beta^{n+1}).

### Alternative routes (consider only if Phases 1 and 2 stall; consult the user first)

- **Pure-spinor or spinorial-cohomology formulation of the F/D dichotomy:** prove once that obstruction classes at weight >= 20 are D-type, hence Bockstein-trivial (v5 sections 5.2 and 5.3).
- **If chart-level work is resumed:** it needs an argument uniform in N, for example representation stability (show the relevant cohomology forms a finitely generated FI- or Sym-module, so finitely many N decide all of them), or a grading by 6n-N with a weight or purity vanishing argument.

## 6. Status of the previous run's results

- Certified results may be used as lemmas, with their stated hypotheses recorded in HYPOTHESES.md.
- The stationary N-descent (stabilizer-line, next8, shifted, middle ...) and the complete-jet / repair-ansatz searches are **frozen**. Do not resume them without a written argument for uniformity in N, approved by the user.
- The ansatz no-gos are data. Before using them, write at most one page on what they mean: is the ansatz class too narrow, or is the local chart problem unsolvable without channel sums or global corrections?

## 7. Working rules

1. **Name the item.** Every task states which item (A to E, or the Phase 3 test) it advances and how its success would change STATUS.md. If it changes no row, do not start it.
2. **Uniformity.** A result for one N, one residue class, one frame or one prime is a test, not progress toward the theorem, unless it comes with a plan for making it uniform.
3. **Stop-loss on ansatz searches.** Before any ansatz or catalogue search, set a size and time budget. After two consecutive no-gos in a family, stop and write the one-page analysis from section 6 before trying anything further.
4. **Characteristic zero.** Mod-p ranks are evidence. Claims need certificates over Q or a valid lifting argument (keep the current good practice).
5. **Hypotheses.** Every result lists the entries of HYPOTHESES.md it depends on. A correction or supersession must update STATUS.md in the same step.
6. **Fewer, better notes.** Write a note only for a result that changes STATUS.md or is needed for replay. Prefer one consolidated note per subproblem over many timestamped fragments.
7. **Checkpoints.** Every four active hours, and before stopping, write a concise handoff (under 3 pages: status table diff, results with replay commands, open decisions) to `collab/handoffs/`. Keep large computational outputs in the working directory, and zip them to Dropbox only at major milestones.
8. **Report and escalate.** At each checkpoint give the user five lines: what moved in STATUS.md, what is next, and any decision needed. Ask the user before switching routes, abandoning a phase, or starting helper agents on new branches.

## 8. Collaboration with Claude (independent reviewer)

A second AI model (Claude, in a separate app) works on this project as an independent reviewer and works on Phase 2. You cannot talk to it directly. The user relays messages, and both sides read and write the shared folder `I8/collab\`.

**Roles.**
- **You:** Phases 0, 1 and 3 and all heavy computation. You own `collab/STATUS.md` and `collab/HYPOTHESES.md`.
- **Claude:** audits your status table, handoffs and key claims against the archive, re-checking selected certificates with independently written code. At each checkpoint it writes a short review recommending continue / adjust / stop for each active line. It also works on Phase 2 (the conceptual mechanism for decomposability) and the literature for the alternative routes.

**Files and ownership** (one writer per file avoids Dropbox sync conflicts):
- `collab/STATUS.md`, `collab/HYPOTHESES.md`: written by you only.
- `collab/handoffs/`: your checkpoint handoffs, one file per checkpoint, named `YYYYMMDDTHHMMSSZ-codex-handoff.md`.
- `collab/reviews/`: Claude's reviews, named `YYYYMMDDTHHMMSSZ-claude-review.md`. Read the newest one before starting each work block.
- `collab/requests/`: one file per request, by either side, named `YYYYMMDDTHHMMSSZ-<codex|claude>-<topic>.md`. A request states the exact question, conventions, inputs (with paths) and the expected form of the answer. Reply in a new file in the same folder whose name ends in `-reply.md` and cites the request. Never edit the other side's files.
- Keep collab small: markdown and small data files only. Large outputs stay in the working directory and are cited by path.

**Review step.** After Phase 0, stop and wait until the user confirms that Claude's review of STATUS.md and HYPOTHESES.md is in `collab/reviews/`, then address it before starting Phase 1. Later reviews do not block your work, but if a review recommends stopping a line, either stop it or reply in `collab/requests/` with your reasons. The user decides disagreements.

## 9. What success looks like

- **Near term:** STATUS.md and HYPOTHESES.md exist, and the seven-point order-2 residues are reduced, with a clear statement of what survives.
- **Medium term:** the multiplicity lemma is proved uniformly (Phase 2), or order 3 is fully decided (Phase 3).
- **End:** every row of STATUS.md proved, with each hypothesis either discharged or stated explicitly as an assumption of the final theorem.
