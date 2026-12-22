"""Heartbeat helper for track D: python3 work/hb.py STATUS "progress" "next_step" [REPORT-ID]"""
import json, sys, datetime, os
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'STATE.json')
s = json.load(open(p))
s['status'] = sys.argv[1]; s['progress'] = sys.argv[2]; s['next_step'] = sys.argv[3]
if len(sys.argv) > 4 and sys.argv[4] not in s['reports_written']:
    s['reports_written'].append(sys.argv[4])
s['updated_utc'] = datetime.datetime.utcnow().strftime('%Y-%m-%dT%H:%M:%SZ')
json.dump(s, open(p, 'w'))
print(json.dumps(s))
