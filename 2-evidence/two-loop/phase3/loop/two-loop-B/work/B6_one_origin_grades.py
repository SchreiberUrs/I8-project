"""All positive reduced hard degrees with regular longitudinal sections on one top origin."""
from B5_soft_stabilizer_slots import slots
from B5_soft_hard_section_replay import mult
from collections import Counter
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).parent
def run():
    out={}
    # With six hard labels the residual flavour has rank three. Longitudinal
    # sections of (L,L,nu) require nu[0]<=L=10-N/3. Thus N<=15.
    for N in (3,6,9,12,15):
        L=10-N//3
        series={}
        for h in (0,1,2):
            d=slots(3,1,N,h);series[h]=d
        labels=Counter()
        for k,v in series[1].items():labels.update(v)
        vals=[]
        for nu,c in sorted(labels.items()):
            if nu[0]>L:continue
            count=mult(6,(L,L)+nu)
            if not count:continue
            adjacent=[]
            for h in (0,1,2):
                vals0=[(i,p,lam,v[nu]) for (i,p,lam),v in series[h].items() if v[nu]]
                adjacent.append(vals0)
            vals.append(dict(label=nu,copies=c,sections=count,adjacent=adjacent))
        out[N]=vals
        print(N,[(v['label'],v['copies'],v['sections']) for v in vals],flush=True)
    refs=[Path(__file__),W/'B5_soft_stabilizer_slots.py',W/'B5_soft_stabilizer_ce.py',W/'B5_mixed_soft_plane.py',W/'B5_soft_hard_section_replay.py']
    doc=dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in refs},grades=out)
    (W/'B6-one-origin-grades.json').write_text(json.dumps(doc,indent=1,default=int)+'\n')
if __name__=='__main__':run()


