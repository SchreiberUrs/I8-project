"""B5/P1 Borel--Weil--Bott local cohomology at the full momentum origin."""
from itertools import combinations,product
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
import json
W=Path(__file__).parent
RHO=(9,7,5,3,1)
def bw(alpha,t):
    xs=(t+9,*(u+v for u,v in zip(alpha,RHO[1:])))
    if 0 in xs or len(set(map(abs,xs)))<5:return None
    i=sum(x<0 for x in xs)+sum(x<y for x,y in combinations(xs,2))+sum(x+y<0 for x,y in combinations(xs,2))
    wt=tuple(a-b for a,b in zip(sorted(map(abs,xs),reverse=True),RHO))
    return i,wt
def main():
    data={};sectors=[('form',(2,2,2,0)),('psi',(3,1,1,1)),('grav',(4,0,0,0))]
    for name,alpha in sectors:
        levels={}
        for t in range(-100+(alpha[0]%2),alpha[0]+3,2):
            r=bw(alpha,t)
            if r and r[0]:
                i,w=r;levels.setdefault(i+1,[]).append((t,w))
        first=next(t for t in range(-25+(1-alpha[0]%2),alpha[0]+1,2) if (a:=bw(alpha,t)) and not a[0])
        assert first==alpha[0]
        # Beyond the lower end all five entries have the same fixed signed ordering
        # with x0 below -max tail, so i=9 and there is no further maximum.
        lim={i:max(t for t,w in ws) for i,ws in levels.items()}
        reg=max(2*i+t for i,t in lim.items())
        assert reg==first
        data[name]=dict(depth=min(lim),max_twice_engineering=max(lim.values()),regularity_twice=reg,
            by_cohomological_degree=lim,exceptional=[(i,t,w) for i,vs in levels.items() if i<10 for t,w in vs],top_regular_tail=lim[10])
    mixtures=[]
    for f in range(8):
        for p in range(8-f):
            g=7-f-p;cs=[data['form']]*f+[data['psi']]*p+[data['grav']]*g
            depth=sum(x['depth'] for x in cs)-11;reg=sum(x['regularity_twice'] for x in cs)
            mixtures.append(dict(form=f,psi=p,grav=g,depth_after_eleven_sums=depth,regularity_twice=reg))
    assert min(a['depth_after_eleven_sums'] for a in mixtures)==3
    assert max(a['regularity_twice'] for a in mixtures)==28
    doc=dict(one_particle=data,mixtures=mixtures,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (
        Path(__file__),W/'B7_global_dimensions.py',W/'B7_intrinsic_char.py')})
    dest=W/'B7-origin-depth.json';dest.write_text(json.dumps(doc,indent=1)+'\n')
    print(data,sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':main()
