"""Prove the order-three subspace dimension by a determining S5 target evaluation."""
from B6_one_origin_exact_orders import W,json,np,sha256,det,raw_int,P,nmod_mat,Hook
from B5_soft_hard_section_replay import mult
from flint import fmpz_mat
from itertools import product,combinations
import random
def dims():
    l=(9,9,2,1,0)
    out=[0,0,0]
    for q in product(*(range(b,a+1) for a,b in zip(l,l[1:]))):
        d=sum(l)-sum(q)
        if d<=2:out[d]+=mult(5,tuple(x for x in q if x))
    return out
def flag(seed):
    rng=np.random.default_rng(1934650+seed);n=2
    z=np.zeros((4,6),np.int64);z[:,:4]=rng.integers(-n,n+1,(4,4));z[:,4]=-z[:,:4].sum(axis=1)
    h=rng.integers(-2,3,4);v=np.zeros_like(z);v[:,:5]=-h[:,None];v[:,5]=5*h
    return z,v
def calc(raw,sg,ws,mod):
    zz,yy=raw
    p=np.array([p for p,t,q in ws]);ts=np.array([t for p,t,q in ws]);qs=np.array([q for p,t,q in ws])
    c=np.zeros((3,len(p),len(sg)),np.int64);c[0]=sg
    for k,idx in [(2,qs),(1,ts),*[(0,p[:,h]) for h in range(7)]]:
        x=zz[k][idx];y=yy[k][idx]
        if not mod and c.dtype!=object:
            bound=int(np.max(np.abs(c)))*(int(np.max(np.abs(x)))+int(np.max(np.abs(y))))
            if bound>=2**61:c=c.astype(object)
        v=c[2]*x+c[1]*y;u=c[1]*x+c[0]*y;c[0]*=x;c[1]=u;c[2]=v
        if mod:c%=mod
    if not mod and c.dtype!=object and int(np.max(np.abs(c)))*len(sg)>=2**62:c=c.astype(object)
    z=c.sum(axis=2)
    return z%mod if mod else z
def run():
    true=dims();assert true==[12,47,81]
    f=Hook(6);keep=np.array([i for i,p in enumerate(f.perms) if p[-1]==5])
    src=W/'B5-one-soft-hook.json';old=W/'B6-one-origin-exact-orders.json'
    ws=json.loads(src.read_bytes())['words'];doc=json.loads(old.read_bytes())
    ker=fmpz_mat(doc['kernel']).transpose();assert (ker.nrows(),ker.ncols())==(96,7)
    rng=random.Random(728211);refs=[]
    sets=[f.two,f.three,f.four];pool=[[],[],[]];heights=(4,3,2,2,2,2,2,2,2)
    def extend(cols,d):
        if len(cols)==len(heights):
            quad,tri,*pairs=cols
            pool[d].append(([f.two.index(q) for q in pairs],f.three.index(tri),f.four.index(quad)));return
        for q in combinations((0,1,2,3,5),heights[len(cols)]):
            n=d+int(5 in q)
            if n>2 or (cols and any(x>y for x,y in zip(cols[-1],q))):continue
            extend([*cols,q],n)
    extend([],0)
    assert [len(z) for z in pool]==[1320,5280,9456]
    for group in pool:
        rng.shuffle(group);refs.append(group[:850])
    piv=[{} for _ in true];rows=[[] for n in true];indices=[[] for d in true]
    for s in range(350):
        z,v=flag(s);zz=raw_int(f,z);yy=[b-a for a,b in zip(zz,raw_int(f,z+v))]
        cur=z.copy();cur[:,5]=v[:,5]
        sub=[t[:,keep]%P for t in raw_int(f,cur)]
        a=[]
        for group in refs:
            px=np.array([w[0] for w in group]);tt=[w[1] for w in group];qq=[w[2] for w in group]
            vec=sub[2][qq]*sub[1][tt]%P*f.sg[keep]
            for i in range(7):vec=vec*sub[0][px[:,i]]%P
            a.append(vec.sum(axis=1)%P)
        active=[]
        for d,u in enumerate(a):
            if len(piv[d])==true[d]:continue
            vec=u.copy()
            for j,h in piv[d].items():
                if vec[j]:vec=(vec-vec[j]*h)%P
            ix=np.flatnonzero(vec)
            if len(ix):
                j=int(ix[0]);piv[d][j]=vec*pow(int(vec[j]),-1,P)%P
                rows[d].append(u.tolist());indices[d].append(s);active.append(d)
        if active:
            b=calc((zz,yy),f.sg,ws,0)
            y=fmpz_mat([[int(n) for n in b[d]] for d in active])*ker
            assert not any(y),(s,active)
        if s%24==23:print(s+1,[len(p) for p in piv],flush=True)
        if all(len(z)==d for z,d in zip(piv,true)):break
    minors=[]
    for d in range(3):
        pp=list(piv[d]);assert len(pp)==true[d]
        dd=int(nmod_mat([[r[i] for i in pp] for r in rows[d]],P).det());assert dd
        minors.append(dict(rows=indices[d],columns=pp,det=dd))
    receipt=dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),old,src)},branching=true,determining=minors,prime=P,reference_words=refs,kernel_dim=7,corner_ranks=doc['corner_ranks'])
    (W/'B6-one-origin-complete.json').write_text(json.dumps(receipt,separators=(',',':'))+'\n')
    print(true,[q['det'] for q in minors],flush=True)
from pathlib import Path
if __name__=='__main__':run()
