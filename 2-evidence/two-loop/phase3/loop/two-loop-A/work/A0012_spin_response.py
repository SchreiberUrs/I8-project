"""Exact linear gravitino response on the aligned, source-free neutral background.
Pauli action units are kept common per insertion; RS inverses include 1/(81 q²).
"""
from A0012_charged_lift import states
from A0012_pauli_metric_split import pmat,rawN,free,exterior,vec,to_int
from A0012_top_waves import *
from A0012_physical_kernels import perf_counter
from functools import cache
from itertools import combinations
from hashlib import sha256
def chart(x,angular,radius):
    h0,vel,_=hdata();H=[add(h,scale(x,v)) for h,v in zip(h0,vel)]
    z=json.loads((TRACK/'work/A0012-nine-plane.json').read_bytes())
    A,B,_=duals(H,z['pivots'],z['free_coordinates'])
    V=[]
    for a,b in zip(A,B):
        y=scale(radius,add(a,scale(angular,b)));V.append(y+(-dot(y,R[:4]),))
    P=[tuple(p)+tuple(v)+(0,) for p,v in zip(H,V)]
    return H,V,P
def integer_mv(A,d):
    if not d:return {}
    A=A.tocsc();out={}
    for j,val in d.items():
        for k in range(A.indptr[j],A.indptr[j+1]):
            i=int(A.indices[k]);out[i]=out.get(i,0)+int(A.data[k])*val
    return {i:x for i,x in out.items() if x}
def mv(A,s,d):
    if not d:return {}
    z,c=to_int(d)
    return {i:s*c*x for i,x in integer_mv(A,z).items()}
def selfdot(p):return 2*dot(p[:5],p[5:10])+p[10]**2
def calc(row,ori,axis,radius=1):
    H,V,P=chart(1,7,radius);F,ww=vp.load_public();T,charge=states(H,ori,axis);spin=9-ori
    assert charge[spin][0]
    h0,_,_=hdata()
    n=slot_n(h0[spin],H[spin],H[spin]);pq,psi=moved(charge[spin],H[spin],n,V[spin],Q(1))
    assert pq==sparse(P[spin])
    S={32*i+k:a for (i,k),a in psi[1].items()}
    G0=[];ward=[]
    for i in range(8):
        f=form(H[i],tuple(F[row][2][i])+(0,))[1][1]
        flux=exterior(vec(P[i]),f);a,s=to_int(flux);G0.append((pmat(a),s))
        low=tuple(P[i][G['dual'](j)] for j in range(11))
        assert not iota(low,f) and not iota(low,flux)
    level={0:S};stats=[];samples={};st=perf_counter()
    for d in range(1,4):
        now={};nz=terms=0;components=0
        for sub in combinations(range(8),d):
            mask=sum(1<<i for i in sub);cur={};p=add(P[spin],*(P[i] for i in sub))
            for i in sub:
                a=mv(*G0[i],level[mask^(1<<i)])
                for j,u in a.items():acc(cur,j,u)
                terms+=bool(a)
            pp=selfdot(p);assert pp
            coords,fac=to_int(sparse(p));k=tuple(coords.get(i,0) for i in range(11))
            out=mv(rawN(k),-fac/(81*pp),cur);now[mask]=out
            if out:
                nz+=1;components+=len(out)
                if len(samples.get(d,[]))<2:samples.setdefault(d,[]).append([sub,min(out),str(out[min(out)])])
        stats.append([d,len(now),terms,nz,components]);level=now
    assert stats[-1][-1]==0
    return dict(stats=stats,examples=samples,seconds=perf_counter()-st)
def main():
    rows=[calc(0,0,0),calc(0,1,1),calc(0,0,0,2)]
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()

