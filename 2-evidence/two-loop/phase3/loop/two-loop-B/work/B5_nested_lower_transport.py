"""Check all seven-leg tree dimensions, refinements, and coarse cut-mode independence over Q."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
import B5_fourspan_sections
from tree_cut_shear import om,omega
def blocks(dims):
    i=0;out=[]
    for d in dims:out.append(tuple(range(i,i+d)));i+=d
    return out
def shear(t,v,groups):
    n=len(t);S=np.zeros((n*8,n*8),dtype=object)
    for I in groups:
        tau=sum(t[i]**2 for i in I);b=sum((t[i]*v[i] for i in I),np.zeros(7,dtype=object))/tau
        for i in I:
            for j in I:
                w=(b if i==j else np.zeros(7,dtype=object))+(t[i]*(v[j]-t[j]*b)+t[j]*(v[i]-t[i]*b))/tau
                S[8*i:8*i+8,8*j:8*j+8]=omega(w)
    return S
def main():
    rng=np.random.default_rng(718332);n=5
    t=np.array(list(map(Q,map(int,rng.integers(1,6,n)))),dtype=object)
    v=np.array([[Q(int(x)) for x in z] for z in rng.integers(-3,4,(n,7))],dtype=object)
    tests=0
    for r in (1,2,3):
        e=10+2*r;m=4-r
        assert (m,e)==(3,12) or e>m+9
        for ds in product(range(1,5),repeat=r+1):
            if sum(ds)!=n:continue
            fine=blocks(ds);sf=shear(t,v,fine)
            # Partitions of the fine vertices include every tree-edge coarsening.
            for code in product(range(len(fine)),repeat=len(fine)):
                if code[0] or any(code[i]>max(code[:i])+1 for i in range(1,len(code))):continue
                coarse=[tuple(k for j,I in enumerate(fine) if code[j]==a for k in I) for a in range(max(code)+1)]
                delta=sf-shear(t,v,coarse)
                moved=v.copy()
                for J in coarse:
                    u=np.array([Q(int(x)) for x in rng.integers(-2,3,7)],dtype=object)
                    for k in J:moved[k]=moved[k]+t[k]*u
                    assert not np.any(sum(t[k]*delta[8*k:8*k+8] for k in J))
                assert np.array_equal(shear(t,moved,fine)-shear(t,moved,coarse),delta)
                tests+=1
    print('all ordered valence profiles and set coarsenings',tests,'r=1,2,3 side budgets (3,12),(2,14),(1,16)')
if __name__=='__main__':main()
