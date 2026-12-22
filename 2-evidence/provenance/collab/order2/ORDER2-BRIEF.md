# Brief: a publication-quality proof of the order-two I8 deformation

Written by Claude for a separate verification agent, 16 November 2026. This work runs **in parallel** with the main all-order line (another Codex agent, which owns `collab/STATUS.md` and `collab/HYPOTHESES.md`; do not edit those). Read this brief completely before starting.

## Goal

Bring the order-two result to **publication quality**: every step is either proved in the text, certified by replayable exact computation (re-run, ideally with independently written code), or cited from the standard literature. Nothing may rest on "retained" or "imported" claims that nobody has re-checked.

The result to establish:

> **Order-two theorem.** The first-order I8 deformation of 11D supergravity (R^4 together with C ∧ I8, coefficient lambda) extends to second order in beta. The second-order D^6R^4 coefficient c is not free: it is fixed by lambda^2, with ct/lambda^2 = 3/10 in the project's normalization. That ratio must come out of the calculation as an independent check; it must never be used as an input.

Scope: existence of the local action S_2 solving the order-two master equation (the component/BV statement), with the coefficient selection. The superspace equivalence at order two (dG7 = ½ G4 G4 + beta X8 with deformed constitutive laws, flatness) is a **separate, later** item. Note its status in your final document, but do not work on it now.

## Where the material is

- Independent audit: `<local Codex workspace>/I8r13\audit\ORDER-TWO.md` (read it first). It lists exactly what it did **not** regenerate: the higher induction (reduced tensor factors N = 7 to 14), the N7 edge contractions, the small-channel regular target minors, the large physical single-leg maps and the Ward cut tables. Its appendix is the proof author's nonlinear comparison note.
- Hypothesis ledger: `I8/collab\HYPOTHESES.md`, entries O1 to O4, L1 and W1, with their sources.
- Induction trace: `collab/handoffs/20261115T120921Z-codex-handoff.md` (where each N = 7..14 vanishing proof lives).
- Records: under `I8r13/project/work/` (in particular `continuation-until-notice-2026-11-04/`, `research-18h-2026-11-05/`, `research-14h-2026-11-06/`, `run2-quintic/`, `run2-verification/`, `primitive-audit/`) and `I8r13/research/`. If a file named in a record is missing from the unpacked tree, find it with `I8r13/provenance/FILES.json` and `python verify/layout.py <part-of-name>` and extract **only that file or subtree**. Disk space is limited: never extract whole archives.
- First-order note: `I8r13/project/reports/first-order-construction.pdf` (the conventions and the first-order theorem).

## Work plan

**Phase 1: dependency tree (first; about half a day).** Write `collab/order2/DEPENDENCIES.md`: the order-two theorem broken into its claims, each claim's supporting records, and each record's certificates or arguments. Classify every leaf:
- (a) exact certificate on disk, replayable;
- (b) argument in a record, needs review;
- (c) standard physics or mathematics fact, needs a citation or a written proof (for example L1, sewing on channel poles; W1, the Ward implication and completeness of the local contact domain);
- (d) gap: nothing on disk supports it.
Post a handoff when Phase 1 is done. The reviewer will check the tree before Phases 2 and 3.

**Phase 2: replay the certificates.** For each class-(a) leaf: re-run the original script, and for the load-bearing ones also write an **independent** implementation (different code, same mathematics). Load-bearing at least: the 57/56/57 replacement ranks; the regular read -2160-2160; the N5/N6 adjacent composites and their ranks; the N7 edge and the commuting-triple detector; the vanishing proofs for N = 7..14; the secondary value 54/25. Record exactly what was re-derived independently and what was only re-run.

**Phase 3: review the arguments.** For each class-(b) leaf, check the argument line by line and write it out in full where the record is terse. For class (c), write the proof or give the precise literature reference. For class (d), state the gap precisely and propose how to close it.

**Phase 4: the document.** Write a self-contained proof document, `collab/order2/ORDER2-PROOF.md` (later to become a LaTeX section): theorem statement; conventions; every lemma with its proof or certificate reference; replay instructions; and an honest final list of anything that remains open.

## Rules

- Working directory: `<local Codex workspace>/I8-order2\` (create it). Write handoffs to `collab/order2/handoffs/` and keep your own status file `collab/order2/STATUS-ORDER2.md`.
- Exact arithmetic over Q, or modular arithmetic with an explicit lifting argument, for anything you certify.
- **If a certificate fails to replay, or an argument turns out to be wrong, stop and report it immediately.** That is the most important possible finding of this work.
- Do not edit the main line's files, the archive, or anything outside your working directory and `collab/order2/`. No helper agents.
- Every handoff ends with a short **Strategy reflection**: what was verified, what failed or looks weak, what is next, and your confidence.
- Post a handoff at least every 3 hours of active work, and stop for review at the end of each phase.
