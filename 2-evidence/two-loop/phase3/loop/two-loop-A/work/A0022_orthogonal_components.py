"""Normalizers of the 3 + 6 + 2 split permute the two SU(4) Schur factors and their rectangular complements."""
from itertools import product
from random import Random
from time import perf_counter
import json
from A0022_orthogonal import *
def calc(n,baseline):
    s=n-4;p=1000000007;ps=character_pairs(s,4*s);pool=set(ps);reps=[]
    def dual(a):return tuple(v for v in (4-j for j in reversed(a+(0,)*(s-len(a)))) if v)
    while pool:
        a,b=min(pool);ac,bc=dual(a),dual(b)
        orbit={(a,b),(b,a),(ac,bc),(bc,ac)};assert orbit<=pool
        pool-=orbit;reps.append((a,b,len(orbit),a==b or a==bc))
    if s==0:return dict(connected=baseline['total'],orbit_bound=baseline['total'],swap_bound=baseline['total'],orbits=[((),(),1)])
    candidates=sorted(v for v in partitions_box(s,8) if sum(v)<=4*s and not sum(v)%2 and len(v)+sum(a>=2 for a in v)<=s)
    def one(pr):
        count=len(candidates);rng=Random(849+n);M=[];Y=[]
        needed=set(k for a,b,_,__ in reps for k in (a,b))
        for j in range(3*count+8):
            flip=j%2 and s%2==0;eig=[1,-1] if flip else ([1] if s%2 else [])
            while len(eig)<s:
                e=rng.randrange(2,pr-1);eig.extend([e,pow(e,-1,pr)])
            h=hroots(eig,8+s+1,pr);hh=hroots([x*x%pr for x in eig],8+s+1,pr)
            ch={x:schur(x,h,False,pr) for x in needed};ci={x:schur(x,hh,False,pr) for x in needed}
            M.append([schur(a,h,True,pr) for a in candidates]);y=[]
            for a,b,size,switch in reps:
                y.append(ch[a]*ch[b]%pr)
                if switch:
                    assert ch[a]==ch[b]
                    y.append((ch[a]**2+ci[a])*pow(2,-1,pr)%pr)
            Y.append(y)
        A=nmod_mat(M,pr);rhs=nmod_mat(Y,pr)
        rr,r=A.transpose().rref();assert r==count
        ix=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(r)]
        L=nmod_mat([M[i] for i in ix],pr).solve(nmod_mat([Y[i] for i in ix],pr));assert A*L==rhs
        return [[int(L[i,j]) for i in range(count)] for j in range(L.ncols())]
    desc=one(p);check=one(1000003);w=[crossed(n,(12,12)+sh) for sh in candidates]
    assert baseline['fibre_dimension']<p
    assert all(0<=v<=baseline['fibre_dimension'] and v%1000003==k for aa,bb in zip(desc,check) for v,k in zip(aa,bb))
    vals=iter(sum(z*t for z,t in zip(m,w)) for m in desc);rows=[];direct=orb=sw=0
    for a,b,size,switch in reps:
        v=next(vals);sym=next(vals) if switch else None
        z=max(sym,v-sym) if switch else v
        assert 0<=z<=v;direct+=size*v;orb+=v;sw+=z
        rows.append([a,b,size,v,sym,z])
    assert direct==baseline['total']
    return dict(connected=direct,orbit_bound=orb,swap_bound=sw,orbits=rows)
def main():
    st=perf_counter();controls();old=load('A0022-orthogonal');ker=load('A0022-rank-three-syzygies')
    rows={n:calc(n,old['rows'][str(n)]) for n in range(4,10)};bud={}
    for level in ('orbit_bound','swap_bound'):
        cap={n:min(old['old_absolute_ceilings'][str(n)],r[level]+ker['pure_rank_three_vanishing'][str(n)]) for n,r in rows.items()}
        bud[level]=dict(cap=cap,total=1+sum(cap.values()))
    print(json.dumps(dict(rows=rows,budgets=bud,previous=old['old_total'],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()

