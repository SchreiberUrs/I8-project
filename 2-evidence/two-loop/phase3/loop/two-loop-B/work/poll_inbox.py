"""Track-B idle polling. Return control to the worker on new work, STOP or resume."""
from datetime import datetime, timedelta, timezone
from pathlib import Path
import json
import re
import sys
import time
from heartbeat_io import publish

TRACK=Path(__file__).resolve().parents[1]
LOOP=TRACK.parent
STATE=TRACK/"STATE.json"
START=datetime(2026,11,18,8,8,10,tzinfo=timezone.utc)

def now():
    return datetime.now(timezone.utc)
def stamp(value):
    return value.strftime("%Y-%m-%dT%H:%M:%SZ")
def control(name):
    return any((p/name).is_file() for p in (LOOP,TRACK))
def incoming():
    return sorted(p.stem for p in (TRACK/"inbox").glob("INSTR-B-*.md") if re.fullmatch(r"INSTR-B-\d+",p.stem))
def reports():
    return sorted(p.stem for p in (TRACK/"outbox").glob("REPORT-B-*.md"))
def handoff_due(current,state):
    known=[START]
    for p in (TRACK/"handoffs").glob("*.md"):
        known.append(datetime.fromtimestamp(p.stat().st_mtime,timezone.utc))
    if current-max(known)<timedelta(hours=2):
        return
    path=TRACK/"handoffs"/(current.strftime("%Y%m%dT%H%M%SZ")+"-idle.md")
    report_list=", ".join(state["reports_written"]) or "None"
    path.write_text(f"# Track B handoff at {stamp(current)}\n\n{state['progress']}\n\n"
        f"Completed reports: {report_list}. Current instruction: {state['instruction']}.\n\n"
        f"## Strategy reflection\n\n{state['next_step']} The latest report contains the "
        "replay and qualifications for the controller's review.\n",encoding="utf-8")
def main():
    state=json.loads(STATE.read_text(encoding="utf-8-sig"))
    if state["status"]!="waiting":
        raise RuntimeError("Idle polling requires waiting status.")
    ordinary_progress=state["progress"]
    paused=ordinary_progress=="paused"
    while True:
        current=now()
        if control("STOP"):
            print("STOP",flush=True)
            return
        issued=incoming()
        done=reports()
        pending=[s for s in issued if s.replace("INSTR-","REPORT-",1) not in done]
        if control("PAUSE"):
            paused=True
            state["progress"]="paused"
            state["next_step"]="Check for removal of PAUSE or a STOP file."
        elif paused:
            print("RESUMED",flush=True)
            return
        elif pending:
            print("NEXT "+pending[0],flush=True)
            return
        else:
            state["progress"]=ordinary_progress
            state["next_step"]="Poll the controller inbox in five minutes and check STOP and PAUSE."
        state["updated_utc"]=stamp(current)
        state["reports_written"]=done
        publish(state,"idle")
        handoff_due(current,state)
        # Bound each actual sleep to one minute; check immediately at the next poll.
        deadline=time.monotonic()+300
        while True:
            remaining=deadline-time.monotonic()
            if remaining<=0:
                break
            time.sleep(min(60,remaining))

if __name__=="__main__":
    main()
