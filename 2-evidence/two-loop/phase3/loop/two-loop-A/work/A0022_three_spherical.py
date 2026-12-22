"""Three-plane full Spin(8) spherical multiplicities on signed-permutation Ward sections."""
from collections import Counter
from functools import cache
from itertools import combinations,combinations_with_replacement
from random import Random
from A0022_orthogonal import *
six=list(combinations(range(4),2))
def indices(xs):
    z=[0]*4
    for j in xs:
        for i in six[j]:z[i]+=1
    return tuple(z)
@cache
def SO6weights(b,j):
    # SU(4) weights of the traceless bth power of the vector six, times its jth exterior power.
    v=Counter(indices(x) for x in combinations_with_replacement(range(6),b))
    if b>=2:
        for x in combinations_with_replacement(range(6),b-2):v[tuple(t+1 for t in indices(x))]-=1
    w=Counter(indices(x) for x in combinations(range(6),j));o=Counter()
    for x,c in v.items():
        for y,t in w.items():o[tuple(a+d for a,d in zip(x,y))]+=c*t
    return {x:v for x,v in o.items() if v}
@cache
def tensor(B,b,j):
    # Weyl alternating straightening of the weight shifts, after quotienting by det on SU(4).
    o=Counter()
    for t,v in SO6weights(b,j).items():
        e=tuple(y+x+3-i for i,(x,y) in enumerate(zip(t,B)))
        if len(set(e))<4:continue
        sg=(-1)**sum(c<d for i,d in enumerate(e) for c in e[:i])
        e=tuple(q-3+i for i,q in enumerate(sorted(e,reverse=True)));o[tuple(v-e[-1] for v in e)]+=sg*v
    assert min(o.values(),default=0)>=0;return o
def pairs(s,a,b):
    box=partitions_box(s,4)
    def transpose(v):return tuple(sum(x>i for x in v) for i in range(4))
    def dual(v):return tuple(t for t in (4-z for z in reversed(v+(0,)*(s-len(v)))) if t)
    groups={}
    for v in box:
        h=transpose(v);groups.setdefault(sum(v),[]).append((v,h,tuple(k-h[-1] for k in h)))
    out=Counter()
    for j in range(7):
        degree=4*s+2*a+2*j
        for nb,bs in groups.items():
            for beta,B,_ in bs:
                cs=tensor(B,b,j)
                for alpha,A,k in groups.get(degree-nb,()):
                    v=cs[k]
                    if v:
                        x,y=(dual(alpha),dual(beta)) if degree>4*s else (alpha,beta)
                        out[tuple(sorted((x,y)))]+=(-1)**j*v
    return {k:v for k,v in out.items() if v}
def count(n,connected):
    controls();s=n-4
    types=[(a,b) for a in range(2*s+1) for b in range(a+1) if a%2==b%2]
    options=[pairs(s,a,b) for a,b in types]
    if not s:return [[0,0,crossed(n,(12,12))]]
    cands=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and sum(v)%2==0 and len(v)+sum(i>=2 for i in v)<=s)
    needed=set(x for q in options for ab in q for x in ab);rng=Random(n*137);size=len(cands)
    def calc(p):
        M=[];rhs=[]
        for i in range(3*size+10):
            flip=s%2==0 and i%2;e=[1,-1] if flip else ([1] if s%2 else [])
            while len(e)<s:
                x=rng.randrange(2,p-1);e+=[x,pow(x,-1,p)]
            h=hroots(e,8+s+1,p);S={x:schur(x,h,False,p) for x in needed}
            M.append([schur(x,h,True,p) for x in cands])
            rhs.append([sum(v*S[a]*S[b] for (a,b),v in q.items())%p for q in options])
        A=nmod_mat(M,p);y=nmod_mat(rhs,p);rr,r=A.transpose().rref();assert r==size
        idx=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(size)]
        L=nmod_mat([M[i] for i in idx],p).solve(nmod_mat([rhs[i] for i in idx],p));assert A*L==y
        return [[int(L[i,j]) for i in range(size)] for j in range(len(types))]
    data=calc(1000000007);check=calc(1000003);c=[crossed(n,(12,12)+a) for a in cands]
    assert connected['fibre_dimension']<1000000007
    h=[comb(s+i-1,i) for i in range(8+s+2)]
    dim=[schur(a,h,True,0) for a in cands]
    assert all(v%1000003==u for zs,ys in zip(data,check) for v,u in zip(zs,ys))
    assert sum(sum(i*v for i,v in zip(dim,zs)) for zs in data)==connected['fibre_dimension']
    rows=[[a,b,sum(i*v for i,v in zip(c,zs))] for (a,b),zs in zip(types,data)]
    assert sum(r[2] for r in rows)==connected['total']
    return rows
def main():
    st=perf_counter();controls();old=load('A0022-orthogonal')['rows'];rows={}
    for n in range(4,10):
        tab=count(n,old[str(n)]);rows[n]=dict(connected=old[str(n)]['total'],spherical=tab,
            full_unoriented=sum(v for a,b,v in tab if a%2==0),below_boost={w:sum(v for a,b,v in tab if a%2==0 and a<w) for w in (2,4,6,8,10,12)})
    print(json.dumps(dict(rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

