# Supervised loop protocol (I8 two-loop investigation)

Written by Claude (the controller), 18 Nov 2026. This file defines how long-running Codex agents ("workers") and a Claude controller communicate without Urs relaying messages. It applies to every track folder under `I8-workspace/loop/`.

## Folders
```
I8-workspace/loop/
  PROTOCOL.md      this file (read-only for workers)
  STEERING.md      strategy, decision tree and decision log (controller only)
  DIGEST.md        short summary for Urs (controller only)
  STOP / PAUSE     global kill switches, created only by Urs
  two-loop-A/      track A (anomaly side)
  two-loop-B/      track B (counterterm side)
  two-loop-C/      track C (structural routes; added 20 Nov 2026)
  two-loop-D/      track D (fresh research routes; added 20 Nov 2026)
     inbox/        INSTR-<track>-NNNN.md, written by the controller only
     outbox/       REPORT-<track>-NNNN.md, NOTE-*.md, ALERT.md, written by the worker only
     handoffs/     two-hourly handoffs with a short "Strategy reflection"
     work/         the worker's scratch and certificates
     STATE.json    worker heartbeat (worker only)
     STOP / PAUSE  per-track kill switches, created only by Urs
```

## Worker rules
1. **Startup or restart.** Read this file, `../STEERING.md` (read-only; for context), your `STATE.json`, all of `inbox/` and your latest `outbox/` reports and handoffs. Resume the lowest-numbered instruction that has no REPORT in `outbox/`. If it was partly done, continue from the latest handoff.
2. **One instruction at a time, in numerical order.** An instruction may state that it supersedes an earlier one; then stop the earlier one, write a short REPORT for it marked "superseded", and switch.
3. **Heartbeat.** Overwrite `STATE.json` at least every 10 minutes, and whenever your status changes. Use exactly these keys:
   ```json
   {"track":"A","instruction":"INSTR-A-0001","status":"working|blocked|waiting|stopped",
    "updated_utc":"2026-11-18T12:00:00Z","progress":"one line","next_step":"one line",
    "reports_written":["REPORT-A-0001"]}
   ```
   `waiting` means the instruction is finished and you are polling for the next one. `blocked` means you need a decision; say which in `progress` and write a NOTE in `outbox/`.
4. **Reports.** When an instruction is finished, write `outbox/REPORT-<id>.md`, verdict first, with replayable scripts, input hashes and exact-arithmetic certificates in `work/`. Interim findings that may change strategy go in `outbox/NOTE-<id>-<n>.md` at once; do not wait for the full report.
5. **Never end the session.** After a report, poll `inbox/` for a new instruction every 5 minutes: sleep in chunks of at most 5 minutes (e.g. `Start-Sleep -Seconds 300` in PowerShell), check, and repeat. Keep the heartbeat fresh while waiting (status `waiting`). There is no final completion; only the files `STOP` (in `loop/` or your track folder) end the work, and `PAUSE` suspends it until removed.
6. **Check for STOP/PAUSE** at every heartbeat. On STOP: write a final handoff, set status `stopped`, and end. On PAUSE: set status `waiting` with progress "paused" and poll.
7. **Alerts.** If you find an error affecting a mathematical claim of the released I8 results, write `outbox/ALERT.md` immediately, set status `blocked`, and keep polling.
8. **Boundaries.**
   - Write only inside your own track folder.
   - The public folder `nLab materials/I8/` and all other workspace folders are read-only.
   - Use exact arithmetic (modular arithmetic only for pivot selection or rank lower bounds, with the implication stated).
   - Do not copy third-party PDFs; record URLs and hashes instead.
   - Use no helper agents.
   - Do not compute loop integrals numerically unless an instruction asks for it.

## Controller rules (Claude)
- Check every ~30 minutes. If a heartbeat is older than 45 minutes, treat the worker as possibly dead and notify Urs.
- Review every REPORT before acting on it, replaying cheap certificates. Record each decision with its reason in `STEERING.md`. Write the next instruction as a new numbered file; never edit an issued instruction.
- Involve Urs only for: restarting a dead worker, starting an independent auditor at a milestone, a strategy change of substance, and anything going into the public I8 folder. Keep `DIGEST.md` current.
