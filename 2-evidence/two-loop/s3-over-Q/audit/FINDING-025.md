# FINDING-025: several §3 steps labelled *checked* cannot be replayed from the release; the π0 qualifier is a blanket paragraph, not attached to the steps it concerns

**Severity:** should fix (FOLLOWUP-002 D3: "every *checked*/*proved* label in §3 must point to a planned file", and "where the target chain rests on π0-agent inputs, label that step *reported (π0-agent inputs withheld)*"). The theorem is not affected.

**Method (checked, S3 auditor).** I copied my redacted mirror (`replay-2/`) to a scratch folder outside the shared folder and ran every replay script that the §3 reports name, under nice 19 on one core.

| §3 item (note `sec-target.tex`) | Script(s) | Result from the release alone |
|---|---|---|
| λ = 1, unit auditor (l. 16) | `audit-units/audit_units.py`, `followup1_checks.py` | run; outputs byte-identical to the released `*_out.json` |
| same | `audit-units/speeds_trace_frame.py` | runs only because it reads `os.environ["HOME"]/mnt/nLab materials/I8/2-evidence/two-loop/gateA/A2-clifford-lab.py`, the operator's local mount (l. 9). A reader gets FileNotFoundError. The writer's path scan missed this (it searched for `$HOME/mnt` as text) |
| physical reads, "checked twice" (l. 16) | `physical-reads-G2/read_*.py`, `rrem_*.py`; `physical-reads-F/code/j_read.py`, `k_read.py`, `kappa_w.py`, … | **fail**: `ModuleNotFoundError: No module named 'insertion_map'` (π0's `twisted/pi0/insertion_map.py`, via `g2common.py` l. 9 and `fr_common.py` l. 7). Neither implementation can be replayed |
| 𝒯_geom, REPORT-calibration (l. 22) | `orientation/check_calibration.py` | **fails**: needs `strategy/agent-B/stages/rows_000.json` (l. 211–213), which exists in the workspace (agent B's non-blind `stages/`) but is not planned |
| 𝒯_geom, REPORT-normalization; factor i, REPORT-pairing; ghost background (orientation) | `orientation/check_normalization.py`, `check_pairing.py`, `check_ghost_background.py` | run, exit 0 |
| 𝒯_geom and factor i (Fable) | `orientation-F/work/s_density.py 1`, `s_sorting.py`, `p_measure.py`; `calibration-F/code/anchors.py`, `phase_checks.py` | run; `s_density_seed1` and the two JSON outputs reproduce. Note: the calibration-F scripts write their outputs into the evidence folder (`../anchors.json`, `../phase_checks.json`, …) |
| ghost background, link-term (l. 25) | `link-term/check_ghost_background_l.py` | **fails**: reads `link-term/inbox/` (not planned), π0's `insertion_map.py` and `theta_signs.py`, and `work/two-loop/gateA/A2-clifford-lab.py` |
| sgn(K₅U), second agent (l. 21) | `link-term/check_classical_sign_c.py` | runs |
| sgn(K₅U), G1 (l. 21, "proved and checked, G1") | the report names `scripts/G1_c4_identity.py` and `s4_I8_vs_X8.py` (REPORT-classical-sign l. 60, 139, 145) | **not planned**: `work/classical-sign/scripts/` (4 small files) is not in the plan |

So the magnitude's "checked twice" (physical reads) and one of the two ghost-background determinations rest on π0-agent files for their replay, yet keep the label *checked*. The paragraph at the end of §3.3 ("Several take conventions … from the files of the π0 agent … are *reported (π0-agent inputs withheld)*") does not say which steps it means, so a reader cannot tell which §3 labels can be replayed.

**Suggested fix.**
1. Attach the qualifier to each step: physical reads "[checked twice by the agents, with the target known; replay needs π0-agent inputs (withheld), so reported here]"; ghost background "[proved, two determinations; the orientation agent's replays from the release, the link-term agent's needs π0-agent inputs (withheld)]".
2. Add `strategy/agent-B/stages/rows_000.json` (after a controller scan) so that `check_calibration.py` runs, or label that replay as not reproducible from the release.
3. Add `work/classical-sign/scripts/G1_c4_identity.py`, `s4_I8_vs_X8.py` (and their `.out` files), or drop "checked" for G1.
4. README: name `speeds_trace_frame.py` with its local-mount input (the public `I8/2-evidence/two-loop/gateA/A2-clifford-lab.py`), and say that the calibration-F scripts and `audit_units.py` write into their own folders, so they should be run on a copy.
