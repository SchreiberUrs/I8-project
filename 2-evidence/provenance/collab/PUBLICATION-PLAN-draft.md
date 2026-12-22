# Draft plan: public release of the I8 project folder (Claude, 17 Nov 2026; for discussion, nothing moved yet)

## Principle
Build the public version as a **separate release snapshot**, `I8-release_yy-mm-dd/`, assembled by copying from the working folder once the agents are idle. The working folder (collab/, the raw archives) stays untouched as the private workspace. Advantages: running agents never break; no private paths or chatter leak by accident; a release can be redone or updated cleanly.

## Proposed layout
```
I8-release_yy-mm-dd/
  README.md               landing page for humans and agents: what this is, main results with status, how to navigate, licence, how to cite, AI-provenance statement
  1-papers/               human-readable
    README.md             one paragraph per document, reading order
    00-results-summary.pdf    2–4 pages: the theorems and their status (proved / audited / conditional / open)
    01-project-overview.pdf   the project write-up (problem, GSS statement, strategy), updated with the outcome
    02-order-two-theorem.pdf  GSS-form order-two paper (from collab/order2/paper)
    03-order-three-obstruction.pdf  Lagrangian, on-shell and one-scale no-go (from order3-paper, order3-onshell, classification)
    src/                  LaTeX sources and bib files for all of the above
  2-evidence/             machine-checkable; for agents and careful readers
    README-for-agents.md  how to navigate, how to replay, what "status" means
    CLAIMS.yaml           one entry per claim: id, statement, status, depends_on, paper section, evidence files, replay command, audit report
    order1/  order2/  order3/   per order: certificates, code, data, REPLAY.md, SHA256SUMS
    audits/               all independent audit reports, with what each did and did not recheck
    literature/           literature notes and cross-checks (Chester–Pufu–Yin, Wang–Yin, Souères–Tsimpis …)
    provenance/           research log: handoffs, reviews, plans, briefs, curated and lightly indexed; shows how the results were obtained
  1-papers_yy-mm-dd.zip
  2-evidence_yy-mm-dd.zip
```
Optional `3-raw-archives/`: the original agent-run archives (the 10 Nov, 13 Nov and 15 Nov handoff and add-on zips, about 14 GB), as they are. Better not in the shared release. Instead, copy into 2-evidence the specific archived lemmas and certificates the proofs cite (the "Nov 8–10" files), so the evidence is self-contained without them.

## Zips
- Zip only the two top folders: 1-papers is small; 2-evidence perhaps a few hundred MB once curated.
- No zips inside zips except replay packets that the scripts expect as packets. Otherwise prefer plain folders, which can be browsed online and read directly by agents.
- Date-stamped names; a SHA256SUMS at the top level.

## Cleaning steps (at release time)
1. **Links:** replace every absolute path (C:/Users/…, Codex output paths, R/project/… paths) by relative paths inside the release; check that no link leaves the release.
2. **Privacy:** remove user names, e-mail addresses, machine names, token or usage counts, and app-internal notes; scan for anything resembling credentials.
3. **Status labels:** every claim in CLAIMS.yaml and in the papers gets one of: proved and independently audited / proved, audit pending / conditional on stated hypotheses / open.
4. **Replay test:** a fresh agent with only the release folder replays every REPLAY.md and reports.
5. **Reader test:** a fresh agent with only the release folder answers a fixed question list (what is proved, where is the proof of X, what does Y assume); fix whatever confuses it.
6. **Human-readable check:** Urs reads 1-papers.

## Decisions for Urs
- Folder names and whether to include provenance (recommended: yes, curated).
- Licence (e.g. CC BY 4.0 for texts, MIT for code).
- Authorship and AI-provenance wording.
- Whether to share the raw archives at all.
- Timing: after the current audits and the order-two paper.
