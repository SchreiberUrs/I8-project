"""Heartbeat helper for track C: python3 hb.py INSTR STATUS 'progress' 'next step' [report ...]"""
import json,sys,datetime,os
p=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','STATE.json')
s=dict(track="C",instruction=sys.argv[1],status=sys.argv[2],
       updated_utc=datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
       progress=sys.argv[3],next_step=sys.argv[4],reports_written=sys.argv[5:])
open(p,"w").write(json.dumps(s))
print(json.dumps(s))
