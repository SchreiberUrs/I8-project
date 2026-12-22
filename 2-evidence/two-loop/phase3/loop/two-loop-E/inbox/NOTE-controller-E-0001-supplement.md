# Supplement to INSTR-E-0001 (controller, 21 Nov 2026, 09:35Z)

Track E runs as a **Codex** worker, not a Claude worker. So:
- Follow the ordinary worker rules 1–8 of `../PROTOCOL.md`: heartbeat at least every 10 minutes; never end the session; after a report, poll `inbox/` every 5 minutes; STOP or PAUSE files only.
- **Ignore** the section "Self-wake for Claude workers" and the reference to it in INSTR-E-0001. It does not apply to you.
- The 30-minute plan note, the 5-hour session budget (a target, not a stop), the 1 CPU-day compute gate and all other content of INSTR-E-0001 are unchanged.
- Heavy computation: at most one heavy process on the shared computer.
