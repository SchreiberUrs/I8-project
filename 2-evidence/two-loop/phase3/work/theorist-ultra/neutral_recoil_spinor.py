"""First regular recoil of a single strict neutral wave, with fixed and with moving rigid spinor."""
from itertools import combinations
from fractions import Fraction as Q
from hashlib import sha256
from collections import Counter
import hard_raw_line as raw
s,ct,rr,hc=raw.s,raw.ct,raw.r,raw.hc
def form(v,dual=0):return {1<<(i+dual):Q(x) for i,x in enumerate(v) if x}
def vector(z,dual=0):return {i+dual:Q(x) for i,x in enumerate(z) if x}
def grad(p,spin):return {32*i+k:a*b for i,a in p.items() for k,b in spin.items() if a*b}
def T(F,spin):return s.add(*((x,s.superflux(F,k)) for k,x in spin.items()))
def ex(a,b):return ct.exterior(form(a),form(b))
def main():
    for path,pin in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==pin
    om={31:Q(1)};m=0;rot=0;hist=Counter()
    for j in (0,1,2,30,100):
        hs,states,_=hc.row(j,0,0);dirs=next(f[2] for i,f,w in hc.fixtures() if i==j)
        for h,a0,(_,C0) in zip(hs,dirs,states):
            if not C0:continue
            a=tuple(a0)+(0,);C={k:Q(x) for k,x in C0.items()};lam=s.add((Q(1,4),ct.gamma(C,om)))
            F=ct.exterior(form(h),C);assert T(F,om)==s.add((-1,grad(vector(h),lam)))
            for i,k in combinations(range(5),2):
                v=tuple(h[k]*int(l==i)-h[i]*int(l==k) for l in range(5))
                if not any(v):continue
                dF=ct.exterior(form(v,5),C);dx=s.add((1,T(dF,om)),(1,grad(vector(v,5),lam)))
                va=sum(x*y for x,y in zip(v,a));strength={}
                for w in range(5):
                    e=tuple(int(l==w) for l in range(5));spin=s.add((Q(2,3)*va,ex(h,e)),(-2*v[w],ex(h,a)))
                    strength.update({32*(5+w)+mask:c for mask,c in spin.items()})
                filtered={k:v for k,v in dx.items() if 5<=k//32<10 and (k%32).bit_count()==2}
                assert filtered==strength and filtered
                hist[bool(va)]+=1;m+=1
                B={1<<(5+i)|1<<(5+k):Q(1,2)};eta=ct.gamma(B,om);dl=ct.gamma(B,lam)
                assert not s.add((1,dx),(1,T(F,eta)),(1,grad(vector(h),dl)))
                rot+=1
    print("fixed-spinor nonzero physical precursor projections",m,dict(hist),"covariant common-spinor rotations",rot,flush=True)
if __name__=="__main__":main()

