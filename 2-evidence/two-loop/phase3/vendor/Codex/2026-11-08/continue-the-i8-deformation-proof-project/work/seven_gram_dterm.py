"""A local scalar D-term and an angular-four non-scalar read at a five-plane."""
from collections import defaultdict
from itertools import combinations, product
from math import lcm
from pathlib import Path
import json
import numpy as np

from seven_hidden_jet_rotation import wedge, sg, add
from seven_fiveplane_boundary import ker, det

P=1009


def cup_pair(a,b):
    out={}
    for i in range(4):
        j=i^1
        for x,v in wedge({1<<(2*i+a):1},{1<<(2*j+b):1}).items():
            add(out,x,(1 if i%2==0 else -1)*v)
    return out


def con(op,state):
    z={}
    for i,a in op.items():
        for j,b in state.items():
            if i&j==i:
                add(z,i^j,a*b*sg(i,i^j))
    return z


def scalar():
    from fractions import Fraction
    p,q,r=cup_pair(0,0),cup_pair(0,1),cup_pair(1,1)
    I=wedge(p,r)
    for m,v in wedge(q,q).items():
        add(I,m,-v)
    top={255:1}
    first=con(q,I)
    c=-Fraction(q[min(q)],first[min(q)])
    assert all(q.get(m,0)+c*first.get(m,0)==0 for m in q.keys()|first.keys())
    mid=wedge(q,I)
    last=con(q,top)
    d=-c*Fraction(mid[min(mid)],last[min(mid)])
    assert all(c*mid.get(m,0)+d*last.get(m,0)==0 for m in mid.keys()|last.keys())
    state={0:1,**{m:c*v for m,v in I.items()},255:d}
    # The other two weight components are obtained by binary little rotations.
    for up,down in [(p,r),(q,q),(r,p)]:
        um=wedge(up,state)
        dm=con(down,state)
        sign=1 if up==q else -1
        assert all(um.get(m,0)+sign*dm.get(m,0)==0 for m in um.keys()|dm.keys())
    scale=lcm(*(v.denominator for v in state.values()))
    return {m:int(v*scale) for m,v in state.items()}


def frame(seed):
    rng=np.random.default_rng(seed)
    la=rng.integers(0,P,(2,7))
    ti=rng.integers(0,P,(2,5))@ker(la)%P
    def extra(base,opp):
        rows=list(base)
        for x in ker(opp):
            if len(ker(np.array(rows+[x])))<7-len(rows):
                rows.append(x)
        return np.array(rows[2:])
    e,f=extra(ti,la),extra(la,ti)
    pair=e@f.T%P
    A=np.concatenate((pair,np.eye(3,dtype=int)),axis=1)
    for j in range(3):
        i=next(i for i in range(j,3) if A[i,j])
        A[[i,j]]=A[[j,i]]
        A[j]=A[j]*pow(int(A[j,j]),-1,P)%P
        for i in range(3):
            if i!=j:A[i]=(A[i]-A[i,j]*A[j])%P
    f=A[:,3:].T@f%P
    assert np.array_equal(e@f.T%P,np.eye(3,dtype=int))
    mats=[np.vstack((ti,e[:2])),np.vstack((la,f[1:]))]*2+[ti,la]*2
    cnt=[len(t) for t in mats]
    tabs=[]
    for t in mats:
        tab=np.zeros(128,dtype=np.int64)
        for s in combinations(range(7),len(t)):
            tab[sum(1<<j for j in s)]=det(t[:,s])
        tabs.append(tab)
    masses=[det(la[:,[i,j]])*det(ti[:,[i,j]])%P for i,j in combinations(range(7),2)]
    assert not any(x==0 for x in masses)
    return cnt,tabs,sum(int(x)**2 for x in masses)%P


def half(states, count, start, bound):
    out=defaultdict(list)
    for masks in product(states,repeat=count):
        occ=tuple(sum((m>>k)&1 for m in masks) for k in range(8))
        if any(i>j for i,j in zip(occ,bound)):
            continue
        sub=[sum(((m>>k)&1)<<(i+start) for i,m in enumerate(masks)) for k in range(8)]
        v=1
        for i,m in enumerate(masks):
            v=v*states[m]
            for before in masks[:i]:
                v*=sg(before,m)
        out[occ].append((*sub,v%P))
    return {k:np.array(v,dtype=np.int64) for k,v in out.items()}


def read(left,right,cnt,tables):
    total=0
    for a,A in left.items():
        b=tuple(x-y for x,y in zip(cnt,a))
        if b not in right:continue
        B=right[b]
        sign=(-1)**sum(a[i]*sum(b[:i]) for i in range(8))
        for batch in range(0,len(A),64):
            sub=A[batch:batch+64]
            val=sub[:,8,None]*B[:,8]
            for k,tab in enumerate(tables):
                val=(val*tab[sub[:,k,None]|B[:,k]])%P
            total=(total+sign*int(val.sum()))%P
    return total


def run():
    states=scalar()
    print('one-leg scalar',states,flush=True)
    cnt=[4,4,4,4,2,2,2,2]
    L=half(states,3,0,cnt)
    R=half(states,4,3,cnt)
    out=[]
    for seed in [617,283,721]:
        c,tabs,dress=frame(seed)
        assert cnt==c
        v=read(L,R,c,tabs)
        out.append(dict(seed=seed,raw=v,dressing=dress,weight20=v*dress%P))
        print(out[-1],flush=True)
    assert any(r['weight20'] for r in out)
    Path(__file__).with_name('seven-gram-dterm.json').write_text(json.dumps(dict(states=states,reads=out)))


if __name__=='__main__':
    run()
