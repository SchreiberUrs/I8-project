"""Small exact rank certificates for the complete formal Killing seed space in each Fourier frame."""
from clebsch_killing_algebra import D,BAS,ward_neutral,rmgrad,hc
from clebsch_killing_lift_rank import rank,reduce,P
from fractions import Fraction as Q
from hashlib import sha256
from collections import Counter
from functools import cache
import numpy as np,json,sys
KNOWN=(0,1,2,4,8,15,16,31)
@cache
def blocks(k,p):
    h=tuple(a+b for a,b in zip(k,p))+(0,);C=tuple(sorted(hc.form(h,p+(0,)).items()))
    z=[ward_neutral(h,C,m) for m in range(32)]
    proj=[rmgrad(h,v)[0] for v in z]
    assert not any(proj[m] for m in KNOWN) and not any(z[m] for m in KNOWN[:-1])
    out=[]
    for giv in (z,proj):
        keys=set().union(*giv);arr=np.array([[reduce(f.get(t,0)) for f in giv] for t in sorted(keys)],np.int64)
        r,_,a=rank(arr);out.append(a[:r])
    return out
def run(save=False):
    rec={};dim=Counter();enlarge=[]
    for j in sorted({j for g,j in D['support']}):
        f=[tuple(x) for x in D['frames'][str(j)]];cells=[blocks(k,p) for k in f[:3] for p in f[3:]]
        R=[rank(np.vstack([a[b] for a in cells])) for b in range(2)]
        rec[str(j)]=[v[0] for v in R];dim[tuple(rec[str(j)])]+=1
        if rec[str(j)]!=[25,24]:enlarge.append(j)
    z=dict(fourier_sha256=sha256((hc.HERE/'clebsch-regular-detector.json').read_bytes()).hexdigest(),prime=P,
       ordered_exterior_masks=list(KNOWN),constant_masks=list(KNOWN[:-1]),
       ranks_constant_then_compensated_by_frame=rec,rank_histogram={str(k):v for k,v in dim.items()},potential_enhanced_frames=enlarge)
    if save:(hc.HERE/'clebsch-killing-frames.json').write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print('actual frames',len(rec),'rank histogram',dim,'possible enhanced frames',enlarge,flush=True)
if __name__=='__main__':run('--save' in sys.argv)

