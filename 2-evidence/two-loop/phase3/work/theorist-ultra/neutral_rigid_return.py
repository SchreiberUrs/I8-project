"""Exact quadratic variation after compensating the actual rigid top on a strict neutral plane."""
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
import hard_raw_line as raw
s,r,B,ct=raw.s,raw.r,raw.B,raw.ct
def main():
    for p,v in raw.hc.PINS.items():assert sha256(p.read_bytes()).hexdigest()==v
    ratios=Counter()
    for j in (0,1,2,30,100):
        hs,states,_=raw.hc.row(j,0,0);fixture=next(f for i,f,w in raw.hc.fixtures() if i==j);dirs=fixture[2]
        chi=[];F=[]
        for i in range(8):
            h=hs[i];C={a:Q(c) for a,c in states[i][1].items()};f=s.derivative(h+(0,)*6,C,1);F.append(f)
            lam=s.add((Q(1,4),ct.gamma(C,{31:1})));chi.append(lam)
            z=s.superflux(f,31)
            assert s.add((1,z),(1,{32*a+m:c*x for a,c in enumerate(h) for m,x in lam.items()}))=={}
        def act(i,j):return s.add(*((a,s.superflux(F[i],m)) for m,a in chi[j].items()))
        count=0
        for i,k in combinations(range(8),2):
            M=ct.exterior({1<<a:x for a,x in enumerate(hs[i][:4])},{1<<a:x for a,x in enumerate(dirs[i])})
            N=ct.exterior({1<<a:x for a,x in enumerate(hs[k][:4])},{1<<a:x for a,x in enumerate(dirs[k])})
            det=ct.exterior(M,N).get(15,0)
            total=s.add((1,act(i,k)),(1,act(k,i)))
            pred=r.clean({32*9+(1<<a):det*(x+y) for a,(x,y) in enumerate(zip(hs[i],hs[k]))})
            if not pred:assert not total;continue
            idx=next(iter(pred));scale=Q(total[idx])/pred[idx];assert total==s.add((scale,pred))
            assert scale==2;ratios[scale]+=1;count+=1
        print("fixture",j,"quadratic physical pairs",count,flush=True)
    print("coefficient of det(h_i,a_i,h_j,a_j) f4 tensor h_ij",ratios,flush=True)
if __name__=="__main__":main()

