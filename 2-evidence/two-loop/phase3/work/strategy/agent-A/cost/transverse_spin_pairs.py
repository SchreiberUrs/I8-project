"""Physical Spin(3) weight content at fixed plane charge and two-extreme-vector spanning.

Integer matrices for raising and lowering provide an independent test on
each of the tensor products of spins that can occur on two external legs.
"""
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from functools import cache
from time import process_time
from cyclic_nine_grades import nmod_mat
from price_root_profiles import COST,read,check_stop
import argparse,json

def species():
    # The massless little vector has two charge axes and five zero weights
    # (one tangent SU(2) vector, normal weight pair, four fixed singlets).
    V=[(-2,0),(2,0),(0,2),(0,-2)]+[(0,0)]*5
    spin=[(a,b) for a,b in product((1,-1),repeat=2) for _ in range(4)]
    add=lambda x,y:(x[0]+y[0],x[1]+y[1])
    H=Counter(add(a,b) for a,b in combinations_with_replacement(V,2));H[0,0]-=1
    C=Counter(add(a,add(b,c)) for a,b,c in combinations(V,3))
    S=Counter(add(a,b) for a in V for b in spin);S.subtract(Counter(spin))
    out={}
    for f,tab,n in [('H',H,44),('C',C,84),('S',S,128)]:
        assert sum(tab.values())==n and min(tab.values())>=0
        for x in sorted({q for q,z in tab}):
            branch={j:tab[x,j]-tab[x,j+2] for j in range(5) if tab[x,j]!=tab[x,j+2]}
            assert min(branch.values())>0 and sum(k*(j+1) for j,k in branch.items())==sum(v for (q,z),v in tab.items() if q==x)
            if branch:out[f,x]=branch
    return out

def cyclic(a,b,p):
    # Sym^a and Sym^b polynomial modules, basis by the two y exponents.
    n=(a+1)*(b+1);up=nmod_mat(n,n,p);down=nmod_mat(n,n,p)
    for i in range(a+1):
        for j in range(b+1):
            k=i*(b+1)+j
            if i:up[k-b-1,k]=i
            if j:up[k-1,k]=j
            if i<a:down[k+b+1,k]=a-i
            if j<b:down[k+1,k]=b-j
    v=nmod_mat(n,1,p);v[b,0]=1;cols=[v];tested=0;rank=1
    while tested<len(cols):
        x=cols[tested];tested+=1
        for g in (up,down):
            z=g*x;test=cols+[z]
            mat=nmod_mat([[int(c[i,0]) for c in test] for i in range(n)],p);r=mat.rank()
            if r>rank:rank=r;cols.append(z)
    assert rank==n
    return rank

def main():
    T=species();ds=sorted({j for bs in T.values() for j in bs});controls={}
    for a,b in product(ds,repeat=2):
        check_stop();r=cyclic(a,b,65521);assert r==cyclic(a,b,1009);controls[str((a,b))]=r
    out={'branch':[[f,q,bs] for (f,q),bs in T.items()],'pair_dimensions':controls}
    (COST/'transverse-spin-controls.json').write_text(json.dumps(out,indent=2)+'\n','ascii')
    for key,bs in T.items():print(key,bs,flush=True)
    print('independent pair spans',len(controls),flush=True)
if __name__=='__main__':main()
