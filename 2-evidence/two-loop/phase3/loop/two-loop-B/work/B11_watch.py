"""Keep the protocol alert heartbeat and poll while the assigned B11 replay is in progress."""
import json,time
from poll_inbox import STATE,control,now,stamp,incoming,reports,handoff_due,publish
def main():
    raw=STATE.read_bytes();s=json.loads(raw)
    if s['status']!='blocked':return
    for _ in range(62):
        for i in range(5):
            time.sleep(60)
            if control('STOP') or control('PAUSE'):
                print('CONTROL',flush=True);return
            if STATE.read_bytes()!=raw:return
        latest=[v for v in incoming() if v>s['instruction'] and v.replace('INSTR','REPORT') not in reports()]
        if latest:print('NEXT',latest[0],flush=True);return
        s['updated_utc']=stamp(now());s['reports_written']=reports()
        publish(s,'alert');raw=STATE.read_bytes();handoff_due(now(),s)
if __name__=='__main__':main()

