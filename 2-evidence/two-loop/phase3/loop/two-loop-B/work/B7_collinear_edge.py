"""True q6 highest-vector tests of the collinear-to-rank-two edge in other types."""
from B5_overlap_hook import A,H,P,terms,inner,harmonic,pairs,ARCH
from itertools import product
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import sys,json
W=Path(__file__).resolve().parent
def specs(w):
    eff=dict(A.C.effective((3,0,0,0)));out=[]
    for lam in A.C.parts(10):
        if lam[0]!=6:continue
        hc=eff.get(tuple(x-lam[-1] for x in lam))
        if not hc:continue
        for s,sm in A.C.decompose(hc).items():
            for pi,pm in A.C.orbital(lam).items():
                n=A.C.tensor_char(pi,H.irr(s)).get(w,0)
                if n:
                    depth=pi[0]+s[0]-w[0]+sum(pi)+sum(s)-sum(w)
                    out.append((depth,A.C.B.dimension(lam),lam,pi,s,pm,sm,n))
    return sorted(out)
def test(w):
    ss=specs(w);print('edge specs',w,len(ss),flush=True);harm=[harmonic(*k) for k in pairs]
    for dep,_,lam,pi,sig,pm,sm,n in ss:
        for si,s in enumerate(A.highest(lam,sig,6,9)):
            for pj,pol in enumerate(P.highest(lam,pi,pm)):
                cs=H.K.highest_pairs(pol,s,pi,sig,w,n)[0] if dep else [None]
                for ci,c in enumerate(cs):
                    b=H.K.paired_terms(c) if dep else P.paired(pol,s)
                    highest_j=max((P.weight(next(iter(z)))[0] for z,v,a in b if z and v),default=0);assert highest_j<=6
                    t=terms(b);v=[inner(h,t) for h in harm]
                    if any(v):
                        doc=dict(type=w,lagrangian=lam,orbital=pi,spin_type=sig,indices=(si,pj,ci),depth=dep,rank2_coordinates=list(map(str,v)),
                            input_hashes={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B5_overlap_hook.py',ARCH/'seven_exact_target_basis.py',ARCH/'seven_physical_coupling.py')})
                        p=W/f'B7-collinear-edge-{w[0]}-{w[1]}.json';p.write_text(json.dumps(doc,indent=1)+'\n')
                        print('nonzero edge',w,lam,pi,sig,list(map(str,v)),sha256(p.read_bytes()).hexdigest(),flush=True);return
        print('evaluated',lam,pi,sig,flush=True)
    print('no read on this flag',w,flush=True)
if __name__=='__main__':test(tuple(map(int,sys.argv[1:3])))
