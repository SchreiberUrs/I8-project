"""One complete weight-20 H C^4 psi^4 invariant evaluation incl. 4!^2 statistical terms.
Dense integer off-shell fields at a generic H9 momentum point; upper and lower chart sizes
can be changed without changing the tensor structure.
"""
from A0012_lower_spin_word import capsule
from A0012_physical_kernels import G,free,M3,IX3
from itertools import permutations
from random import Random
from fractions import Fraction as Q
from time import perf_counter
from statistics import median
import json
def dual(i):return G['dual'](i)
def dot(a,b):return sum(x*b[dual(i)] for i,x in enumerate(a))
def parity(p):return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
def main():
    rs=Random(190671);typ,ps,_,_,_=capsule();C=[i for i,t in enumerate(typ) if t=='C'];S=[i for i,t in enumerate(typ) if t=='S']
    rr=lambda:rs.randrange(-2**23,2**23)
    hv={(i,j):rr() for i in range(11) for j in range(i,11)}
    cf={i:[rr() for _ in M3] for i in C};ff={i:[[rr() for m in range(32)] for j in range(11)] for i in S}
    B=[[G['bil']({i:1},{j:1}) for j in range(32)] for i in range(32)]
    forms=free()[0].tocoo();sg=list(zip(map(int,forms.row),map(int,forms.col),map(int,forms.data)))
    blades=[]
    for i in range(11):
        T=[]
        for u in range(32):
            for v in range(32):
                m=sum(B[u][a]*b for a,b in G['gamma'](i,{v:1}).items())
                if m:T.append((u,v,m))
        blades.append(T)
    def evaluate(ps,hv,cf,ff):
        hd={(i,j):sum(x*y*hv[tuple(sorted((dual(a),dual(b))))] for a,x in enumerate(ps[i]) for b,y in enumerate(ps[j])) for i in S for j in C}
        cd={(i,j):sum(z*cf[i][k]*cf[j][l] for k,l,z in sg) for i in C for j in C}
        pp={(i,j):dot(ps[i],ps[j]) for i in S for j in C};sd={}
        for i in S:
            for j in S:
                if i==j:continue
                cur=[sum(ff[i][a][u]*ff[j][dual(a)][v]*w for a in range(11) for u,v,w in b) for b in blades]
                for c in C:sd[i,c,j]=sum(u*v for u,v in zip(cur,ps[c]))
        z=0
        for a,b,c,d in permutations(C):
            x=cd[a,c]*cd[b,d]
            for s in permutations(S):
                i,j,k,l=s;z+=parity(s)*x*hd[i,a]*sd[i,b,j]*sd[k,c,l]*pp[j,a]**4*pp[l,d]**3
        return z
    t=[];ans=[]
    for _ in range(3):
        st=perf_counter();v=evaluate(ps,hv,cf,ff);t.append(perf_counter()-st);ans.append(v)
    assert v and len(set(ans))==1
    perm=[list(p) for p in ps];i,j=S[:2];perm[i],perm[j]=perm[j],perm[i];ff[i],ff[j]=ff[j],ff[i]
    assert evaluate(perm,hv,cf,ff)==-v
    assert evaluate([[2*x for x in p] for p in perm],hv,cf,ff)==-v*2**18
    print(json.dumps(dict(value=str(v),mod65537=v%65537,median_seconds=median(t),samples=t,formal_statistical_terms=576,
       scope='one labelled and fully Bose/Fermi symmetrized H C^4 psi^4 invariant with 18 derivatives, dense 23-bit integer wave entries, setup excluded; verifies fermion exchange and degree scaling'),indent=2))
if __name__=='__main__':main()
