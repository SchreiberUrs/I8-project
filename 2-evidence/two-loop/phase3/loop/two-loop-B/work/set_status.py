"""Set the track state, checking both control-file locations before publication."""
from datetime import datetime,timezone
from pathlib import Path
import json,sys
from heartbeat_io import TRACK,STATE,publish
from poll_inbox import control,incoming,reports
def main():
    instruction,status,progress,next_step=sys.argv[1:]
    if control("STOP"):
        print("STOP")
        return
    if control("PAUSE"):
        status,progress,next_step="waiting","paused","Poll control files for STOP or removal of PAUSE."
    record=dict(track="B",instruction=instruction,status=status,
                updated_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                progress=progress,next_step=next_step,reports_written=reports())
    publish(record,"manual")
    print(json.dumps(json.loads(STATE.read_bytes()),ensure_ascii=True),incoming())
if __name__=="__main__":
    main()
