"""Necessary regularity jets at a rank-one soft block on the five-plane boundary."""
from itertools import combinations
from math import comb
from fractions import Fraction
from functools import cache
import json,sys,numpy as np
import geometric_trace_map as M
import geometric_flag_basis as F
import geometric_radial_jet as J
import three_dimensional_trace as H
B=M.B;root=M.root
@cache
def soft_casimir(mask):
    h=(mask&255).bit_count()-4
    out={mask:h*(h+2)}
    for i,c in B.wedge(B.forms[0],{mask:1}).items():
        for x,y in combinations(range(8),2):
            w=B.forms[0].get((1<<x)|(1<<y),0)
            if not w:continue
            v=B.remove(i,x)
            if v:
                u=B.remove(v[0],y)
                if u:B.add(out,u[0],4*c*w*v[1]*u[1])
    return {k:v for k,v in out.items() if v}
def operators(recs,p):
    oo=[[] for _ in range(4)]
    for r in recs:
        a,b=r['a'],r['b']
        for h in range(r['geometric_multiplicity']):
            for j,v in enumerate(B.basis(a,b,h)):
                w=v
                for d in range(4):
                    w=B.summed([(u,soft_casimir(k)) for k,u in w.items()]+[(-d*(d+2),w)])
                    oo[d].append({k:u*pow(comb(a-b,j),-1,p)%p for k,u in w.items()})
    out=[]
    for cols in oo:
        idx=sorted(set().union(*cols));mat=np.array([[v.get(i,0) for v in cols] for i in idx],dtype=np.int64)
        _,_,ids=M.rr(mat,p);out.append(mat[ids])
    return out
def bracket(a,b,p):return (a[:,None]*b[None,:]-a[None,:]*b[:,None])%p
def data(seed,p,d):
    rng=np.random.default_rng(seed);L=rng.integers(-8,9,(2,6));sq=rng.integers(-8,9,(2,6))
    g=bracket(*L,p);v=int(g[0,1]);assert v%p
    inv=np.array([[L[1,1],-L[0,1]],[-L[1,0],L[0,0]]])*pow(v,-1,p)%p
    sq[:,:2]=(-inv@L[:,2:5]@sq[:,2:5].T).T%p
    corr=-inv@L[:,-1]%p
    e=np.zeros(6,dtype=np.int64);e[-1]=1
    ec=0*e;ec[:2]=corr
    # A hard test functional in the kernel of both angle rows.
    y=0*e;y[2:5]=rng.integers(-5,6,3);y[:2]=-inv@L[:,2:5]@y[2:5]%p
    l0=L.copy();l0[:,-1]=0;l1=L-l0
    t0=sq.copy();t0[:,-1]=0;t1=0*sq;t1[:,-1]=sq[:,-1];t2=0*sq;t2[:,:2]=np.outer(sq[:,-1],corr)%p
    z0=[l0,l1,0*l0,0*l0];z1=[t0,t1,t2,0*t0]
    def pairs(z):
        return [sum(bracket(z[j][0],z[k-j][1],p) for j in range(k+1))%p for k in range(d+1)]
    ga,st=pairs(z0),pairs(z1);lx=[];ly=[];u2=[];u4=[];det=[];s=[]
    for k in range(d+1):
        def vec(ss):
            ar=np.zeros((20,6),dtype=np.int64)
            for h,(a,b,c) in enumerate(H.tri):ar[h,[a,b,c]]=ss[[b,c,a],[c,a,b]]
            return ar
        lx.append((vec(st[k])@e+(vec(st[k-1])@ec if k else 0))%p)
        ly.append(vec(st[k])@y%p)
        u2.append(np.array([st[k][i,j] for i,j in H.edges]))
        u4.append(np.array([H.parity(t+c)*ga[k][c] for t in F.minors[4] for c in [tuple(sorted(set(range(6))-set(t)))]]))
        sm=sum(ga[j]*st[k-j]%p for j in range(k+1))%p
        s.append(np.array([sm[i,j] for i,j in H.edges]))
        val=0
        for j,ds in enumerate((e,ec)[:min(k+1,2)]):
            for a,b in H.edges:
                if a<2:continue
                seq=(a,b,0,1);c=tuple(sorted(set(range(6))-set(seq)))
                val+=(ds[a]*y[b]-ds[b]*y[a])*H.parity(seq+c)*st[k-j][c]
        det.append(int(val)*pow(v,-1,p)%p)
    assert det[0]
    return u2,u4,lx,ly,det,s
def waves(recs,seed,p,d):
    u2,u4,x,y,areas,s=data(seed,p,d)
    mul=lambda a,b:J.series_product(a,b,d,p)
    out=[[] for _ in range(d+1)];col=0
    for r in recs:
        a,b,n=r['a'],r['b'],r['n'];k=a-b
        tt=np.arange(k+1,dtype=np.int64)[:,None];proj=[(v[None,:]+tt*w[None,:])%p for v,w in zip(x,y)]
        ws={2:[v[None,:] for v in u2],3:proj,4:[v[None,:] for v in u4]}
        af=[1]+[0]*d
        for j in range(b):af=mul(af,areas)
        pol=[]
        for tab in r['tableaux']:
            tab=tuple(map(tuple,tab));jets=[F.sym_table(tab,n)[None,:].astype(np.int64)]+[0]*d
            for z in tab:jets=mul(jets,[v[:,F.maps[z]] for v in ws[len(z)]])
            js=mul(af,[v.sum(axis=1)%p for v in jets])
            pol.append([M.vander(k,p)@v%p for v in js])
        for h in range(r['geometric_multiplicity']):
            arr=np.zeros((d+1,k+1,97),dtype=np.int64);arr[:,:,col:col+len(pol)]=np.array(pol).transpose(1,2,0);col+=len(pol)
            if (a,b)==(8,0):
                source=[np.zeros(k+1,dtype=np.int64) for _ in range(d+1)]
                for A in H.tri:
                    if A[0]:continue
                    C=tuple(sorted(set(range(6))-set(A)))
                    sets=[[[int(v[H.Ei[t]]) for v in s] for t in combinations(w,2)] for w in (A,C)]
                    m=list(map(sum,zip(*sets[0])));rhs=[0]*(d+1)
                    for aa,bb,cc in sets:
                        u=mul(mul(aa,bb),cc);v=mul(m,list(map(sum,zip(mul(aa,bb),mul(bb,cc),mul(cc,aa)))))
                        rhs=[(r0+2*z-t)%p for r0,z,t in zip(rhs,u,v)]
                    rhs=mul(rhs,J.invseries(m,d,p))
                    for w in (A,C):
                        term=[v[:,H.Ti[w]] for v in proj]
                        for _ in range(4):rhs=mul(rhs,term)
                    source=[(v+w)%p for v,w in zip(source,rhs)]
                arr[:,:,-1]=np.array([-M.vander(k,p)@v%p for v in source])
            for j in range(d+1):out[j].extend(arr[j])
    assert col==96
    return [np.stack(z) for z in out]
def radial_matrix(p):
    obj=json.loads((root/'radial-rational-solution.json').read_text())
    cv=lambda s:Fraction(s).numerator*pow(Fraction(s).denominator,-1,p)%p
    arr=np.zeros((83,97),dtype=np.int64);arr[:,obj['columns']]=np.eye(83,dtype=np.int64)
    arr[:,obj['dependent']]=np.array([[cv(s) for s in row] for row in obj['reconstruction']])
    return arr
def main(p,d):
    recs=json.loads((root/'geometric-flag-basis.json').read_text());ops=operators(recs,p)
    mats=[radial_matrix(p)];seeds=[];out=[]
    for s in range(1,50):
        try:ww=waves(recs,931+s,p,d)
        except (AssertionError,ValueError):continue
        seeds.append(931+s)
        for j,w in enumerate(ww):
            mat=ops[j]@w%p;mats.append(mat)
            _,piv,sel=M.rr(np.vstack(mats),p)
            out.append(dict(seed=931+s,j=j,rank=len(piv),rhs=96 in piv))
        print(s,[(z['rank'],z['rhs']) for z in out[-(d+1):]],flush=True)
        if 96 in piv or len(seeds)>=12:break
    (root/f'five-soft-boundary-{p}-{d}.json').write_text(json.dumps(dict(seeds=seeds,rows=sel,steps=out),indent=1))
if __name__=='__main__':main(*map(int,sys.argv[1:3]))
