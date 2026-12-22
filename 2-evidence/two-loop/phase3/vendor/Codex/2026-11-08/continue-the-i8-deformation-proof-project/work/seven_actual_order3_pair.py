"""Build the signed and conjugacy-averaged actual sextic used at a septimal pair pole."""
from fractions import Fraction as Q
from math import prod,lcm
from itertools import combinations
import json,random
import numpy as np
import five_gram_verify as V
import seven_six_dimensional_pair_map as M
import seven_fock_calibration as F
P=M.P

def limits(G,sol,tabs):
    assert all(x.denominator==1 for x in G.flat)
    ell=max(2,max(int(abs(x)) for x in G.flat))
    def s(i,j):return int(M.S.N.det(G[:4,[2*i,2*i+1,2*j,2*j+1]]))
    mm=[abs(sum(s(i,j) for i,j in combinations(t,2))) for t in V.J.tri[:10]]
    assert all(mm)
    den=2*16*24*40*lcm(*(x.denominator for x in sol))*lcm(*mm)
    # Per-feature l1 bound in the detector variables including all Lorentz/Klein contractions.
    one=2**52*ell**16
    length=max(len(t) for sec in tabs for _,t in sec)
    size=sum(1+abs(x.numerator) for x in sol)
    height=den*2**64*(size+1)*one**max(length,7)
    return den,height

def main(seed=428):
    G=M.S.frame(seed);sol,_=V.inputs();tabs=V.J.tables()
    den,limit=limits(G,sol,tabs);mod=1;primes=[];xx=None
    u0=V.F.frame(seed)[:3]
    basis=np.array([i for i in range(65536) if len({((i>>(4*j))&15).bit_count() for j in range(4)})==1],dtype=np.int64)
    for p in V.GS.primes():
        if den%p==0:continue
        op,bs=V.op(p)
        try:rows=V.J.calc(tabs,op,tuple(np.array(v%p,dtype=np.int64) for v in u0),p,0,1)[0]
        except (AssertionError,ValueError):continue
        c=np.array([x.numerator*pow(x.denominator,-1,p)%p for x in sol],dtype=np.int64)
        # Contact minus the appended negative twice-unit exchange equals the old twice-unit solution.
        # The physical six-wave triple residue in the present normalization is -2 T^4 (Pi_A+Pi_B).
        val=V.raw((rows[:,-1]-rows[:,:139]@c)%p,bs,p)[:,0][basis].astype(np.int64)
        val=val*(den%p)%p
        if xx is None:xx=val.astype(object)
        else:
            dlt=(val-np.array(xx%p,dtype=np.int64))*pow(mod%p,-1,p)%p
            xx=xx+mod*dlt.astype(object)
        mod*=p;primes.append(p)
        if len(primes)%12==0:print('sextic reconstruction bits',mod.bit_length(),'of',(2*limit).bit_length(),flush=True)
        if mod>2*limit:break
    assert mod>2*limit
    raw={int(k):Q(int(v if v<=mod//2 else v-mod),den) for k,v in zip(basis,xx) if v}
    assert all(abs(x*den)<=limit for x in raw.values())
    unit={}
    for k in basis:
        m=int(k);kk,sg=F.star(m);v=(raw.get(m,0)+sg*raw.get(kk,0))*Q(1,2)
        if v:unit[m]=v
    data={m:x*Q(4)**(2-m.bit_count()//4) for m,x in unit.items()}
    phi=np.array([Q(x) for x in (2,-3,5,7)])
    l,t,g,h,kap=M.split(G,phi);rng=random.Random(731)
    rec=[]
    for n in range(1,6):
        rows=[M.tests(B,rng,n) for B in (l,l,t,t)]
        vals=M.read([data],rows,[g,g,h,h],G,kap);rec.append(str(vals[0]))
        for j,B in enumerate((l,l,t,t)):
            for k in range(n):rows[j][k]+=B[k%4]*Q(k+1,5)
        assert vals==M.read([data],rows,[g,g,h,h],G,kap)
    out=dict(frame=seed,unit='coefficient of symbolic lambda*c',denominator_bound=den,height_bound=limit,modulus=mod,primes=primes,raw_before_conjugacy=len(raw),sextic={str(k):str(v) for k,v in data.items()},septimal_pair_reads=rec)
    (P.root/f'seven-actual-order3-pair-{seed}.json').write_text(json.dumps(out,separators=(',',':')))
    print('sextic all-state support',len(data),'pair tests',rec,flush=True)

if __name__=='__main__':main()
