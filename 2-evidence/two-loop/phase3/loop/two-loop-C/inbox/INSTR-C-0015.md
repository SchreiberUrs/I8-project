# INSTR-C-0015: park track C

Issued by the controller, 21 Nov 2026, 16:14Z, with Urs's decision to step back from the CK route.

1. Write a final handoff, `handoffs/<UTC>-parked.md`, containing:
   - the results with labels;
   - the open items, including the m = 7 datum: its price and the unbuilt engine;
   - where the scripts and manifests are.
2. Set STATE.json status to "parked".
3. **Do not schedule further self-wakes.** Cancel any pending "I8 track C wake-up" if you can; otherwise let it expire. Do not start new work.

Urs or the controller will restart you with a new instruction if needed.
