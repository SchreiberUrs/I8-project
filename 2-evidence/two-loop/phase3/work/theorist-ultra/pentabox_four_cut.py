"""Connected 2,3,3-valent cut with three external clusters, evaluated using three KLT trees."""
from hashlib import sha256
from itertools import combinations,permutations,product
import json
from pathlib import Path
import sys
import numpy as np

from pentabox_tree_pair import Currents,Generic,LAYOUTS,bases,inv

def split(w,K):
    """Two finite-field null vectors summing to prescribed nonnull K."""
    p=w.p
    a,A=w.pair(6)
    for _ in range(20):
        z=np.array([w.rng.randrange(1,p) for i in range(10)])
        if not z@a%p:
            continue
        z=(z-a*(int(z@z%p)*inv(2*(z@a)%p,p)%p))%p
        if not z@K%p:
            continue
        x=z*(int(K@K%p)*inv(2*(K@z)%p,p)%p)%p
        y=(K-x)%p
        assert x@x%p==y@y%p==0
        return x,y
    raise ArithmeticError('unlucky null split')

def tensors(w,labels,cutids,k,e,ferm):
    p=w.p
    ids=tuple(labels)+tuple(cutids)
    A,B,K=bases(ids,k,p)
    vc=Currents(w,k,e,cutids)
    fc={}
    for i,j in ferm:
        open_ids=tuple(z for z in cutids if z not in (i,j))
        fc[i,j]=Currents(w,k,e,open_ids)
    out=[]
    for o in A+B:
        g=vc.gluons(o).reshape((10,)*len(cutids)).T
        mats={(i,j):c.fermions(o,i,j) for (i,j),c in fc.items()}
        out.append((g,mats))
    return out[:len(A)],out[len(A):],K

def apply_axis(M,T,i,p):
    return np.moveaxis(np.tensordot(M,T,axes=(1,i))%p,0,i)

def triangle(w,arr,pr,slash):
    p=w.p
    h=inv(2,p)
    (gU,FU),(gV,FV),(gW,FW)=arr
    a,b,c,d=range(5,9)
    U=pr[a]@gU%p@pr[b]%p
    W=apply_axis(pr[d],apply_axis(pr[c],gW,1,p),2,p)
    B=gV.reshape(10,-1)@W.reshape(10,-1).T%p
    glu=int(np.sum(U*B)%p)
    V=FV[d,c]@slash[c]%p
    W=FW[c,d]@slash[d]%p
    trace=np.einsum('iab,jba->ij',V,W)%p
    pair=int(np.sum(U*trace)%p)*h%p
    box=[]
    X=FU[b,a][0]@slash[a]%p
    for f,g in ((c,d),(d,c)):
        V=(X@FV[a,f]%p)@slash[f]%p
        W=FW[f,b]@slash[b]%p
        trace=np.einsum('iab,jba->ij',V,W)%p
        box.append(int(np.sum(pr[g]*trace)%p)*h%p)
    return (glu+pair+sum(box))%p

def physical(w,U,V,W,mom,e,ref):
    p=w.p
    a,b,c,d=range(5,9)
    sets=((U,(a,b),(mom[a],mom[b]),((b,a),)),
          ((V,),(a,c,d),(-mom[a],mom[c],mom[d]),((d,c),(a,c),(a,d))),
          ((W,),(b,c,d),(-mom[b],-mom[c],-mom[d]),((c,d),(c,b),(d,b))))
    data=[]
    for labs,ids,qs,f in sets:
        k={i:w.k[i] for i in labs}
        k.update({i:q%p for i,q in zip(ids,qs)})
        assert not any(sum(k.values())%p)
        data.append(tensors(w,labs,ids,k,e,f))
    pr={i:w.projector(ref,q) for i,q in mom.items()}
    sl={i:w.slash(q) for i,q in mom.items()}
    A,B=[np.array([triangle(w,z,pr,sl) for z in product(*(side[j] for side in data))]) for j in (0,1)]
    K=np.kron(np.kron(data[0][2],data[1][2])%p,data[2][2])%p
    return int(A@(K@B%p)%p),A,B

def routed(w,U,V,W,q,plus):
    p=w.p
    parts=[0]*3;counts=[0]*3
    for order in permutations(range(5)):
        for t,layout in enumerate(LAYOUTS):
            for h,path in enumerate(layout):
                if len(path)!=len(U) or {order[i] for i in path}!=set(U):
                    continue
                others=[i for i in range(3) if i!=h]
                for js in product(*(range(len(layout[i])+1) for i in others)):
                    labs=[order[j] for i,k in zip(others,js) for j in layout[i][:k]]
                    if len(labs)!=1:
                        continue
                    vFirst=labs[0]==V
                    for inner in ((7,8),(8,7)):
                        starts={h:(-q[5] if vFirst else -q[6])%p}
                        cuts={h:(0,len(U))}
                        for i,j,f in zip(others,js,inner):
                            K=sum((w.k[order[l]] for l in layout[i][:j]),start=np.zeros(10,dtype=np.int64))
                            starts[i]=((1 if vFirst else -1)*q[f]+K)%p
                            cuts[i]=(j,)
                        assert not any(sum(starts.values())%p)
                        den=1
                        for i,P in enumerate(layout):
                            m=starts[i].copy()
                            for j in range(len(P)+1):
                                if j not in cuts[i]:
                                    den=den*int(m@m%p)%p
                                if j<len(P):
                                    m=(m-w.k[order[P[j]]])%p
                        if len(plus) not in (2,3):
                            continue
                        v=w.v if len(plus)==2 else w.u
                        i,j=plus if len(plus)==2 else [i for i in range(5) if i not in plus]
                        num=int(w.s[order[3],order[4]]*(starts[0]@v%p)%p)*pow(int(w.s[i,j]),2,p)%p
                        counts[t]+=1
                        parts[t]=(parts[t]+num*num*inv((2,4,4)[t]*den,p))%p
    return sum(parts)%p,counts,parts

def run():
    out=[]
    for p in (1009,65537):
        for seed,V,W in ((51,3,4),(63,0,3),(69,1,4)):
            w=Generic(p,seed)
            U=tuple(i for i in range(5) if i not in (V,W))
            for trial in range(20):
                a,b=split(w,(-sum(w.k[i] for i in U))%p)
                c,d=split(w,(a-w.k[V])%p)
                mom=dict(zip(range(5,9),(a,b,c,d)))
                ref=w.reference([[v] for v in mom.values()])
                try:
                    routed(w,U,V,W,mom,(0,1))
                    physical(w,U,V,W,mom,{j:w.u if j<2 else w.v for j in range(5)},ref)
                except ValueError:
                    continue
                break
            for plus in ((0,1),(0,2),(3,4),(0,2,3),()):
                e={j:w.u if j in plus else w.v for j in range(5)}
                x,A,B=physical(w,U,V,W,mom,e,ref)
                y,counts,parts=routed(w,U,V,W,mom,plus)
                if '--debug' not in sys.argv:
                    assert x==-(2**14)*y%p,(p,seed,plus,x,y,x*inv(y,p)%p if y else None)
                else:
                    print(p,seed,plus,x,y,x*inv(y,p)%p if y else None,counts)
                if plus==(0,1):
                    t,G,H=physical(w,U,V,W,mom,e,w.reference([[v] for v in mom.values()]))
                    assert np.array_equal(A,G) and np.array_equal(B,H)
                    e[V]=w.k[V]
                    _,G,H=physical(w,U,V,W,mom,e,ref)
                    assert not np.any(G) and not np.any(H)
                out.append(dict(prime=p,seed=seed,plus=plus,singletons=[V,W],trial=trial,
                                physical=x,candidate=y,counts=counts,parts=parts))
    return out

if __name__=='__main__':
    tests=run()
    print('four-line tree cuts',len(tests),'nonzero',sum(v['physical']!=0 for v in tests))
    if '--save' in sys.argv:
        root=Path(__file__).resolve().parent
        out=dict(inputs={f:sha256((root/f).read_bytes()).hexdigest() for f in ('pentabox_four_cut.py','pentabox_tree_pair.py')},tests=tests)
        (root/'pentabox-four-cut.json').write_text(json.dumps(out,separators=(',',':'))+'\n')


