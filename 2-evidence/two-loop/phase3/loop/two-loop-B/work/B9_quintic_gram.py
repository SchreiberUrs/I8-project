"""Five-field full-superspace plane columns on the nonambient scalar amplitude."""
from itertools import combinations,permutations,product,combinations_with_replacement
from fractions import Fraction as Q
from functools import cache
from math import gcd,lcm
from random import Random
from pathlib import Path
from collections import defaultdict
import hashlib,json
from B8_nine_plane_d9 import W
from B4_five import cycles
from flint import fmpq_mat
F4=list(combinations(range(8),4));pairs=list(combinations(range(5),2));per=list(permutations(range(5)))
def mask(s):return sum(1<<i for i in s)
def elems(m):return tuple(i for i in range(8) if m>>i&1)
def sign(s):return (-1)**sum(i>j for k,i in enumerate(s) for j in s[k+1:])
def gamma(g,x):
    if g==6:return x,(-1)**x.bit_count()
    a=g//2;c=(-1)**(x&((1<<a)-1)).bit_count()
    return (x^(1<<a),c) if (x>>a&1)==(g%2) else (0,0)
def gn(i,j):
    mat={}
    for h in range(8):
        for a,b,s in ((i,j,1),(j,i,-1)):
            k,v=gamma(b,h);k,w=gamma(a,k)
            if v*w:mat[k,h]=mat.get((k,h),0)+s*v*w
    return {ij:v for ij,v in mat.items() if v}
def act(M,shape):
    S=set(shape);d={}
    for k,j in enumerate(shape):
        for i in range(8):
            v=M.get((i,j),0)
            if v and (i==j or i not in S):
                u=list(shape);u[k]=i;key=tuple(sorted(u))
                d[key]=d.get(key,0)+v*sign(u)
    return d
def invariant(generators,basis):
    eq=defaultdict(lambda:[0]*len(basis))
    for a,G in enumerate(generators):
        for col,s in enumerate(basis):
            for key,v in act(G,s).items():eq[a,key][col]+=v
    red,rk=fmpq_mat(list(eq.values())).rref()
    assert rk+1==len(basis)
    piv={next(i for i in range(len(basis)) if red[j,i]):j for j in range(rk)}
    k=next(i for i in range(len(basis)) if i not in piv)
    y=[Q(1) if i==k else -Q(str(red[piv[i],k])) for i in range(len(basis))]
    D=lcm(*(a.denominator for a in y))
    return {q:int(t*D) for q,t in zip(basis,y) if t}
def model():
    sig=invariant([gn(i,j) for i,j in combinations(range(7),2)],F4)
    om=invariant([gn(i,j) for i,j in combinations([0,1,2,3,6],2)],list(combinations(range(4,8),2)))
    # The invariant bivector on the 4 of Spin(5) also defines its symplectic identification with its dual.
    J=fmpq_mat([[om.get((i,j),0)-om.get((j,i),0) for j in range(4,8)] for i in range(4,8)])
    J=J.inv();C=defaultdict(Q);H={}
    for s,a in sig.items():
        left=tuple(i for i in s if i<4);right=tuple(i-4 for i in s if i>=4);assert len(right)==2
        comp=tuple(i for i in range(4) if i not in right)
        H[mask(left)|mask(tuple(4+i for i in comp))]=a*sign(right+comp)
        for u,v in combinations(range(4),2):
            i,j=right
            co=Q(str(J[u,i]*J[v,j]-J[u,j]*J[v,i]))
            C[mask(left)|(1<<(4+u))|(1<<(4+v))]+=a*co
    C={m:v for m,v in C.items() if v}
    ma=sorted(set(C)|set(H))
    i,j=next((i,j) for i,j in combinations(ma,2) if C.get(i,0)*H.get(j,0)!=C.get(j,0)*H.get(i,0))
    test={i:-C.get(j,0),j:C.get(i,0)}
    assert sum(H.get(m,0)*v for m,v in test.items())
    return H,C,test
def br(x,y):return x[0]*y[1]-x[1]*y[0]
def kin(seed):
    R=Random(seed);L=[(1,0),(0,1)]+[(R.randrange(-7,8),R.randrange(-7,8)) for i in range(3)]
    b=[(R.randrange(-7,8),R.randrange(-7,8)) for i in range(3)]
    T=[tuple(-sum(L[k+2][i]*b[k][j] for k in range(3)) for j in range(2)) for i in range(2)]+b
    aa=[br(L[i],L[j]) for i,j in pairs];bb=[br(T[i],T[j]) for i,j in pairs]
    assert all(aa+bb)
    return aa,bb
def reorder(masks):
    a=tuple(j for m in masks for j in elems(m))
    return sign(a)
@cache
def contractions(masks):
    count=[sum((m>>f)&1 for m in masks) for f in range(8)]
    if any(c not in (2,3) for c in count):return None
    res=mask(tuple(i for i,c in enumerate(count) if c==3))
    if res not in TEST:return None
    sg=reorder(masks)*reorder((255,255,0,0,res));A=[];B=[]
    for f in range(8):
        sel=tuple(i for i,m in enumerate(masks) if m>>f&1)
        if len(sel)==2:B.append(pairs.index(sel))
        else:
            comp=tuple(i for i in range(5) if i not in sel);A.append(pairs.index(comp));sg*=sign(sel+comp)
    return res,sg,tuple(sorted(A)),tuple(sorted(B))
def build(spec,der):
    pcode={}
    for pp in per:
        typ=tuple(spec[i] for i in pp)
        if typ not in pcode:
            items=product(*(ST[t].items() for t in typ));co=defaultdict(Q)
            for ti in items:
                masks,vals=zip(*ti);c=contractions(masks)
                if c:
                    m,sg,a,b=c
                    for v in vals:sg*=v
                    co[a,b]+=sg*TEST[m]
            pcode[typ]={k:v for k,v in co.items() if v}
    pats={};rules=[]
    for edges in der:
        orb=[]
        for pp in per:
            pos=[pp.index(t) for t in range(5)];pairs2=tuple(sorted(pairs.index(tuple(sorted((pos[i],pos[j])))) for i,j in edges))
            orb.append((tuple(spec[i] for i in pp),pairs2))
        key=tuple(sorted(orb))
        if key not in pats:pats[key]=edges;rules.append((edges,orb))
    return pcode,rules
def product_list(z,indices):
    t=1
    for i in indices:t*=z[i]
    return t
def count_masses():
    total=[0]*7;anti=[0]*7
    for pp in per:
        a=[pairs.index(tuple(sorted((pp[i],pp[j])))) for i,j in pairs]
        f=[1]+[0]*6
        for u in cycles(a):
            for k in range(u,7):f[k]+=f[k-u]
        for u in cycles(pp):
            for k in reversed(range(u,7)):f[k]-=f[k-u]
        for k in range(7):
            total[k]+=f[k];anti[k]+=f[k]*sign(pp)
    return [v//120 for v in total],[v//120 for v in anti]
H,C,TEST=model();ST={'+':{15:1},'-':{240:1},'s':H}
def main():
    d,od=count_masses();assert d[6]==5 and od[4]==0
    geom=[]
    for seed in range(2340,2640):
        try:aa,bb=kin(seed)
        except AssertionError:continue
        geom.append((seed,aa,bb))
        if len(geom)==10:break
    cols=[];labels=[];piv=[];chosen=[]
    for sp in ('++--s','+-sss','sssss'):
        se=tuple(sp);D=list(combinations_with_replacement(pairs,2));pols,rec=build(se,D)
        values=[]
        for seed,aa,bb in geom:
            mom=[x*y for x,y in zip(aa,bb)]
            vk={t:sum(v*product_list(aa,a)*product_list(bb,b) for (a,b),v in p.items()) for t,p in pols.items()}
            values.append([sum(vk[t]*mom[i]*mom[j] for t,(i,j) in orb) for edges,orb in rec])
        for i,(e,orb) in enumerate(rec):
            v=[q[i] for q in values]
            if fmpq_mat([[str(t) for t in y] for y in chosen+[v]]).rank()>len(chosen):
                chosen.append(v);labels.append([sp,e])
                if len(chosen)==5:break
        print(sp,'rank',len(chosen),flush=True)
        if len(chosen)==5:break
    mat=fmpq_mat([[str(t) for t in y] for y in chosen])
    cols=[]
    for j in range(len(geom)):
        trial=cols+[j]
        if fmpq_mat([[mat[i,t] for t in trial] for i in range(mat.nrows())]).rank()>len(cols):cols=trial
    M=fmpq_mat([[mat[i,j] for j in cols] for i in range(mat.nrows())]);det=M.det()
    out=W/'B9-quintic-gram.json'
    out.write_text(json.dumps(dict(rank=len(chosen),recipes=labels,seeds=[geom[j][0] for j in cols],
        matrix=[[str(M[i,j]) for j in range(M.ncols())] for i in range(M.nrows())],det=str(det),
        scalar={str(k):str(v) for k,v in H.items()},ambient={str(k):str(v) for k,v in C.items()},
        test={str(k):str(v) for k,v in TEST.items()},symmetric=d,alternating=od,
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B4_five.py')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('pivots',labels,'det mod1009',int(det)%1009,hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':main()
