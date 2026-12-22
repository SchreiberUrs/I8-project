"""Leading angular-four images from two transverse traceless scalar insertions."""
from collections import defaultdict
from functools import cache
from itertools import combinations,combinations_with_replacement,permutations,product
from pathlib import Path
import json
import numpy as np

from seven_gram_dterm import P, scalar, frame, half, read, sg, wedge, cup_pair, con
from seven_fiveplane_boundary import ker,det


def inverse(a):
    rows=len(a)
    A=np.concatenate((a.copy(),np.eye(rows,dtype=np.int64)),axis=1)%P
    for j in range(rows):
        i=next(i for i in range(j,rows) if A[i,j])
        A[[i,j]]=A[[j,i]]
        A[j]=A[j]*pow(int(A[j,j]),-1,P)%P
        for i in range(rows):
            if i!=j:A[i]=(A[i]-A[i,j]*A[j])%P
    return A[:,rows:]


def transverse_basis(kind=14):
    omega=np.kron(np.eye(2,dtype=np.int64),np.array([[0,1],[-1,0]]))
    rng=np.random.default_rng(2619)
    masks=list(range(256))
    basis={}
    orbit=[]
    twoforms=[]
    for trial in range(50):
        A=np.eye(4,dtype=np.int64)
        for _ in range(3):
            u=rng.integers(-4,5,4)
            A=(A+np.outer(u,u@omega@A))%P
        assert np.array_equal(A.T@omega@A%P,omega%P)
        def rotate(slots):
            f={0:1}
            for slot in slots:
                s,a=divmod(slot,2)
                f=wedge(f,{1<<(2*i+a):int(A[i,s]) for i in range(4)})
                f={m:v%P for m,v in f.items() if v%P}
            return f
        if kind==14:
            f=rotate((0,1,4,5))
        else:
            f=rotate((0,1))
            high=rotate((0,1,4,5,6,7))
            q=cup_pair(0,1)
            lo=wedge(q,f); hi=con(q,high)
            key=next(k for k,v in lo.items() if v%P)
            coeff=-lo[key]*pow(hi[key]%P,-1,P)%P
            f.update({m:v*coeff%P for m,v in high.items()})
        for i,j in ((0,0),(0,1),(1,1)):
            a=wedge(cup_pair(i,j),f)
            b=con(cup_pair(1-i,1-j),f)
            assert all((a.get(k,0)+(1 if i!=j else -1)*b.get(k,0))%P==0 for k in a.keys()|b.keys())
        orig=np.array([f.get(m,0) for m in masks],dtype=np.int64)
        vec=orig.copy()
        for i,red in sorted(basis.items()):
            vec=(vec-vec[i]*red)%P
        nz=np.flatnonzero(vec)
        if len(nz):
            i=nz[0];basis[i]=vec*pow(int(vec[i]),-1,P)%P
            orbit.append(orig)
            twoforms.append([int(A[i,0]*A[j,2]-A[j,0]*A[i,2])%P for i,j in combinations(range(4),2)])
        if len(orbit)==kind:break
    assert len(orbit)==kind
    V=np.array(orbit)
    dual=V[:,::-1]*np.array([sg(255^m,m) for m in masks])
    gram=dual@V.T%P
    assert np.array_equal(gram,gram.T)
    return V,inverse(gram),np.array(twoforms,dtype=np.int64)


def transverse_tensor(kind=14):
    V,inv,_=transverse_basis(kind)
    cas=V.T@inv@V%P
    assert np.array_equal(cas,cas.T)
    return {(int(i),int(j)):int(cas[i,j]) for i,j in zip(*np.nonzero(cas))}


def pair_half(cas,states,cnt):
    out=defaultdict(list)
    for (m,n),v in cas.items():
        for t,x in states.items():
            ms=(m,n,t)
            a=tuple(sum(h>>k&1 for h in ms) for k in range(8))
            if any(z>u for z,u in zip(a,cnt)):continue
            masks=[sum((h>>k&1)<<i for i,h in enumerate(ms)) for k in range(8)]
            val=v*x*sg(m,n)*sg(m,t)*sg(n,t)
            out[a].append(masks+[val%P])
    return {a:np.array(z,dtype=np.int64) for a,z in out.items()}


edges=list(combinations(range(7),2))


def dresses(size=2):
    group=[a+b for a in permutations(range(size)) for b in permutations(range(size,7))]
    def map_word(w,pm):
        return tuple(sorted(tuple(sorted((pm[i],pm[j]))) for i,j in w))
    seen=set()
    out=[]
    for w in combinations_with_replacement(edges,2):
        if w in seen:continue
        orbit={map_word(w,g) for g in group}
        seen.update(orbit)
        out.append((w,orbit))
    return out


def reordered(tables,perm):
    masks=np.arange(128)
    m=np.zeros(128,dtype=np.int64)
    signs=np.ones(128,dtype=np.int64)
    for i,j in enumerate(perm):
        m|=(masks>>i&1)<<j
        for h in range(i):
            if perm[h]>j:signs*=1-2*((masks>>i&1)*(masks>>h&1))
    return [tab[m]*signs%P for tab in tables]


def run():
    st=scalar();cnt=[4]*4+[2]*4
    cas=transverse_tensor();L=pair_half(cas,st,cnt);R=half(st,4,3,cnt)
    single=half(st,3,0,cnt)
    words=dresses()
    result=[]
    for seed in (617,283,721,733,859,971,1081,1231,1277,1309,1373,1453,1487,1523,1567,1597):
        try:
            _,tables,total_dress=frame(seed)
        except AssertionError:
            continue
        mass={s:int(tables[4][sum(1<<i for i in s)])*int(tables[5][sum(1<<i for i in s)])%P
              for s in edges}
        assert sum(x*x for x in mass.values())%P==total_dress
        vals=[0]*len(words)
        for pair in edges:
            perm=pair+tuple(i for i in range(7) if i not in pair)
            value=read(L,R,cnt,reordered(tables,perm))
            for k,(_,orbit) in enumerate(words):
                d=sum(mass[tuple(sorted(perm[i] for i in a))]*mass[tuple(sorted(perm[i] for i in b))]
                      for a,b in orbit)
                vals[k]=(vals[k]+d*value)%P
        sr=read(single,R,cnt,tables)*total_dress%P
        result.append(dict(seed=seed,values=[sr]+vals))
        rank=len(result)-len(ker(np.array([r['values'] for r in result]).T))
        print('seed',seed,'rank',rank,flush=True)
    from geometric_trace_map import rr
    mat=np.array([r['values'] for r in result])
    _,cols,rows=rr(mat,P)
    minor=det(mat[rows][:,cols])
    assert minor
    print('rank',len(cols),'minor',minor,'columns',cols,flush=True)
    Path(__file__).with_name('seven-gram-dterm-pair.json').write_text(json.dumps(dict(
        prime=P,terms=len(cas),seeds=result,words=[w for w,_ in words],rows=list(map(int,rows)),
        columns=list(map(int,cols)),minor=int(minor))))


if __name__=='__main__':
    run()
