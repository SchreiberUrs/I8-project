"""Independent small exact controls for the projective conjugation and UV moments."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial,prod
import json
from A0006_native_moments import table
from A0006_primitive_cost import forest
from A0006_mixed_form import algebra,paths
from A0006_benchmark import controls

def shift(m,i):return (-1)**((m&((1<<i)-1)).bit_count())
def add(z,i,c):
    if c:
        z[i]+=c
        if not z[i]:del z[i]
def compose(op,z):
    out=defaultdict(Q)
    for m,c in z.items():
        for k,t in op(m).items():add(out,k,c*t)
    return out
def algebra_test():
    x=(2,3,-1,5);v=(3,-7,4,2);a=sum(p*q for p,q in zip(x,v));count=0
    for j in range(4):
        S=[[Q((i==j)*v[t]+(t==j)*v[i],x[j])-Q((i==j)*(t==j)*a,x[j]**2)
            for t in range(4)] for i in range(4)]
        assert all(sum(S[i][t]*x[t] for t in range(4))==v[i] for i in range(4))
        def B(m):
            z=defaultdict(Q)
            for i in range(4):
                for t in range(4):
                    p=2*i;q=2*t+1
                    if m>>p&1 and m>>q&1:
                        add(z,m^(1<<p)^(1<<q),-S[i][t]*shift(m,q)*shift(m^(1<<q),p))
            return z
        for g in range(2):
            def dx(m):
                return {m|1<<(2*i+g):x[i]*shift(m,2*i+g) for i in range(4) if not m>>(2*i+g)&1}
            def dv(m):
                return {m^(1<<(2*i+1-g)):(1-2*g)*v[i]*shift(m,2*i+1-g) for i in range(4) if m>>(2*i+1-g)&1}
            for m in range(256):
                L=compose(B,dx(m));R=compose(dx,B(m))
                for k,n in R.items():add(L,k,-n)
                assert dict(L)==dv(m);count+=1
    return count
def uv():
    names,F=algebra(paths);T,records,_=table(4)
    U=defaultdict(int);P=F**4
    for e,c in P.terms():U[sum(e[:4]),sum(e[4:7])]+=int(c)*prod(factorial(j) for j in e)
    assert dict(U)==dict(T) and len(P)==records
    _,(_,V),den=forest()
    # Bilinear channel mass polynomial and scalar forest are multiaffine cubics.
    assert all(max(e)==1 and sum(e)==3 for e,c in V.terms())
    return dict(fourth_power_records=records,all_moment_entries=len(T),sparse_cross_terms=len(V))
if __name__=='__main__':controls();print(json.dumps(dict(conjugation_actions=algebra_test(),uv=uv()),indent=2))

