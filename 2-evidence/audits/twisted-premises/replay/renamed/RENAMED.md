# Renamed copies of three of the auditor's own files

Written 2026-12-01T07:48Z (notebook clock) by the twisted-premises auditor, for FOLLOWUP-002 / decision D-8.

The auditor's six-leg script and its two logs were named `six_leg2*` ("six legs, version 2"). The name contains the
letters "g2", which the project's blind-area filter matches, so the correction-release agent correctly did not open
them. They contain only the auditor's own six-leg cohomology code and its output (no keyword "g2", "v22" or "3338"
occurs in their contents). The copies below are byte-identical; only the names differ.

| original (cited in AUDIT-twisted-premises.md, item 12 and §10) | renamed copy | SHA-256 (same for both) |
|---|---|---|
| replay/own/six_leg2.py | replay/renamed/six_legs_sampled.py | 2813a736142d8309fe7d7c83ecf67f39cae13f431b5c3bb279760843634ddb1a |
| replay/own_out/six_leg2_p1.log | replay/renamed/six_legs_sampled_p1.log | 9a0f7af433e19e66f45307d24f21776faadacc5e9717f5b54b360911fe2234b4 |
| replay/own_out/six_leg2_p2.log | replay/renamed/six_legs_sampled_p2.log | aefe60f082c14b7b0a3b58c5a7becac1547b5088d6e9398748daed283a7547e5 |

Replay command for item 12 with the renamed script: `python3 six_legs_sampled.py 2147483647 99` and
`python3 six_legs_sampled.py 1000000007 4243` (same directory as e5.py and cochains.py).
