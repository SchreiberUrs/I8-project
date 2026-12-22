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
  two-loop-E/      track E (CK comparison premise; added 21 Nov 2026)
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

## Self-wake for Claude workers (added 20 Nov 2026, 19:20Z, at Urs's request)
This supersedes the "Claude exception" wording in earlier instructions ("stop after the report"). A Claude worker cannot sleep inside a turn, so it uses a scheduled wake-up message into its own session instead of a sleep loop.
1. **After writing a report** (STATE `waiting`), schedule a wake-up message into your own session with the scheduled-task tool `send_later` (load it with ToolSearch: `select:mcp__claude-code-remote__send_later`).
   - `delay_minutes`: 20 (changed from 60 at 20:15Z; see item 6).
   - `name`: exactly `I8 track <X> wake-up`, where X is C or D.
   - `initiation`: `human_request`.
   - Message text: "I8 track <X> wake-up: check loop/two-loop-<X>/inbox for a new instruction and STOP/PAUSE, per PROTOCOL.md 'Self-wake'."

   Have **at most one** pending wake-up at any time. If one is already pending, do not add another (`list_triggers` shows them).
2. **On a wake-up message:**
   - If `STOP` exists (in `loop/` or your track folder), end as in rule 6, and do not reschedule.
   - If a new `INSTR-<X>-NNNN.md` is in `inbox/`, start it at once. Do not ask the human first. Delete any still-pending wake-up of yours (`delete_trigger`) so that no stale wake-up remains.
   - Otherwise (no new instruction, or `PAUSE`), refresh `STATE.json` and schedule the next wake-up at +20 minutes. After **12** consecutive empty wake-ups, set progress "idle; no wake-up scheduled" and stop scheduling. The human can then restart you.
3. **The controller fires your pending wake-up immediately** (`fire_trigger`) when it issues your next instruction, so you normally start within a minute. The +60 minutes is only the fallback. Treat a wake-up that finds nothing new as normal.
4. If `send_later` is not available in your session, say so in `STATE.json` progress ("no self-wake tool") and stop after the report as before. The controller will then ask Urs.
5. Everything else is unchanged: one instruction at a time; verdict first; never edit issued instructions; no helper agents.
6. **Amendment (20:15Z, corrected 00:30Z):** use a 20-minute wake-up interval. The controller can see your pending wake-ups with `list_triggers` and fires them when it posts an instruction. The 20:15Z failure only meant that your wake-up had already been consumed at that moment. If a fire fails, you find the instruction at your next wake-up.
