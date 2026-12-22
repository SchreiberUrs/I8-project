"""Read A's four-dimensional GX wall control and test every 3111 radial weight."""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
import json
W=Path(__file__).parent;A=W.parents[1]/'two-loop-A'/'work'
def run():
    inp=A/'A0010-gxwall.json';raw=json.loads(inp.read_bytes());s=raw['all_35_splits'];assert len(s)==35
    exponent={3:2,4:0,5:2,6:2};rows=[]
    for entry in s:
        q=entry['split'];ns=[v for v in q if v>=3];h=3-len(ns)
        if h in (0,3):
            assert min(entry['D4_R5_order'],entry['R4_D5_order'])>=11
            why='radial numerator degree at least eleven, quadratic wall'
        elif h==2:
            assert entry['R4_D5_order']>7 and exponent[ns[0]]<3
            why='isolated quartic soft leg needs degree three'
        else:
            assert entry['D4_R5_order']>7 and sum(exponent[i] for i in ns)!=3
            why='quartic soft pair needs total degree three'
        rows.append([q,why])
    out=dict(inputs={k:sha256((A/k).read_bytes()).hexdigest() for k in ('A0010_gxwall.py','A0010-gxwall.json')},exponents=exponent,excluded=rows)
    (W/'B6-3111-wall.json').write_text(json.dumps(out,indent=1)+'\n');print(len(rows),'triple amplitude splits excluded')
if __name__=='__main__':run()
