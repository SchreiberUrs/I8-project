"""Exact longitudinal low-positive-graviton attachment of the raised-high 3330 test.
The two unraised high dotted scales have target degree zero. At finite high
scales take the tau^2 coefficient first, prior to setting either to zero."""
from A0011_low_mhv import F,br,bases,central,read,W,bw,controls,np,Q
from A0011_source_frame import data
from replay_A0010 import digest
from math import comb
from pathlib import Path
import json
def run(rs,ref,balanced=True,xi=None):
    F.setring((2,1,1));tau,s,y=[F.var(i) for i in range(3)];xi=list(xi or central.XI)
    xi[1]+=y;sc=[tau,s,F.const(0),F.const(0)]
    if balanced:
        _,bb=data(rs,xi,sc,0,F.const(0),F);l=[b[:2,0] for b in bb];t=[b[2:,1] for b in bb]
    else:
        l=[np.array([F.const(1),F.const(0)],object) for _ in range(3)]+[np.array([v,F.const(1)],object) for v in xi]
        t=[(1,0),(0,1),(-1,-1)]+[[h*p for p in r] for h,r in zip(sc,rs)]
        for k in (0,1):
            for h,r,ell in zip(sc,rs,l[3:]):l[k]=l[k]-ell*(h*r[k])
    b=l[3];r=rs[0];ids=[0,1,2,4,5,6]
    assert all(not sum(l[i][a]*t[i][h] for i in range(7)) for a in range(2) for h in range(2))
    base=br(t[0],t[1]);A=br(l[ref],b);fac=F.const(0)
    for i in ids:
        if i==ref:continue
        den=br(b,l[i]);e=br(l[ref],l[i]);delta=br(r,t[1]) if i==0 else br(t[0],r) if i==1 else F.const(0)
        fac+=br(r,t[i])/(den*A**2)*sum(comb(8,n)*base**(8-n)*(tau*A*delta)**n*e**(2-n) for n in range(3))
    p,q=bases([l[i] for i in ids]);rows=[-12*q*fac,12*(q-p)*fac]
    return [[str(F.const(z).v[F.coords.index(k)]) for z in rows] for k in [(2,0,0),(2,1,0),(2,1,1)]]
def main():
    controls();old=read(W/'A0010-3330-reference-0.json');z=run(old['flag'],2,False)
    assert list(map(Q,z[0]))==[Q(x) for x in old['summary']['3'][2:4]],(z,old['summary']['3'])
    hs=read(bw/'B7-hard-flags.json')['3330/new high']['flags'][0];a,b=[(y,-x) for x,y in hs]
    rs=[b,a,(2,3),(-1,2)];src=run(rs,2);alt=run(rs,5);assert src==alt,(src,alt)
    return dict(hard_rays=rs,source='y channel, unraised shifted k0, positive-helicity graviton, low-first',
      minimal_h0_h1=src[0],one_higher_scale_without_velocity=src[1],first_higher_y_h0_h1=src[2],
      GX_and_h2_to_h7=0,reference_legs=[2,5],old_minimal_replayed=z[0],
      sha256={p.name:digest(p) for p in (Path(__file__),W/'A0011_source_frame.py',W/'A0010-3330-reference-0.json',
      W/'A0010-graviton-lower.json',bw/'B7-3330-high.json',bw/'B7-hard-flags.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
