"""Pointwise literal q, physical occupancy cut and projected Koszul homotopy versus the packed rows."""
from B6_ordinary_3321 import get,sgn,beta,SCALE,np,Path
from random import Random
from fractions import Fraction
def decode(key):
    fs=[[(1,0,3,2)[(key>>(8*f+2*j))&3] for j in range(4)] for f in range(4)]
    neg=sum((3+j+f)*v.bit_count() for f,a in enumerate(fs) for j,v in enumerate(a))
    neg+=sum(fs[f][j].bit_count()*fs[g][m].bit_count() for j in range(4) for m in range(j+1,4) for f in range(4) for g in range(f))
    return sum(v<<(8*j+2*f) for f,a in enumerate(fs) for j,v in enumerate(a)),(-1)**neg
def fast_one(i,k,z):
    x=k&255;H=k>>8;v=Fraction(0);ib=1<<i
    if not x&ib:return v
    for s,c in z.items():
        b=s&255;K=s>>8
        if b&~(x^ib) or H&~K:continue
        diff=K^H;U=(x^ib)^b
        inds=[j for j in range(24) if diff>>j&1];flav=[j%8 for j in inds]
        if len(set(flav))!=len(flav) or sum(1<<j for j in flav)!=U:continue
        inv=sum(a>b0 for h,a in enumerate(flav) for b0 in flav[h+1:])
        v+=c*beta(x.bit_count(),b.bit_count())*sgn(ib,x^ib)*sgn(b,U)*sgn(diff,H)*(-1)**inv
    return v
def literal(key,z,caps=(2,6,6,4)):
    u,phase=decode(key);v=Fraction(0)
    for b in range(32):
        t=1<<b
        if u&t:continue
        k=u|t
        if any(((k>>(8*j))&255).bit_count()<n for j,n in enumerate(caps)):continue
        v+=sgn(t,u)*fast_one(b%8,k,z)
    return v*phase*SCALE
def run():
    rng=Random(282521);w=Path(__file__).parent;ts=[]
    for r,z in enumerate(get()):
        sums={};ks=[]
        for c in range(6):
            a=np.load(w/f'B6-3321-r{r}-c{c}.npy')
            sums.update({int(k):int(v) for k,v in a})
            if len(a):ks.extend(int(k) for k,v in a[rng.sample(range(len(a)),min(10,len(a)))])
        for k in ks:
            v=literal(k,z)
            assert v==sums[k],(r,k,v,sums[k])
        ts.append(len(ks))
    print('direct compact-normalized ordinary monomials',ts)
if __name__=='__main__':run()

