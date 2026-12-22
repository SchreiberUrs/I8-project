"""Rank of bottom Ward variations with independent invisible intermediate charges."""
from collections import Counter,defaultdict
from itertools import combinations,permutations
from hashlib import sha256
from pathlib import Path
import bottom_ward_rank as bw
import charge_sewing as c

HERE=Path(__file__).resolve().parent
PIN={"bottom_ward_rank.py":"d458ee2c9411a801e26ffc401a2de1ed78b36d5568fe28b5051df67962a20268",
     "charge_sewing.py":"87abd480dfbbdaf0f0ae10176cb301e41aa86696b4c3cf5bde18d22bf8f8e045"}
order=tuple(range(5))
point=(1,2,3,4,5,6)


def variation(A,leg,eta):
    z={}
    for j,uv in enumerate(bw.pairs):
        term=bw.sign_to_ferm(leg,A[leg],uv)
        if term is not None and eta[j]:
            w,sgn=term
            z[leg,w]=sgn*eta[j]
    return z


def generators(order,point):
    nodes=c.r.cut.routed(order,point)
    out=[]
    for n in range(10):
        eta=tuple(int(j==n) for j in range(10))
        out.append((order,eta))
    for k in range(1,5):
        for b in range(5):
            eta=tuple(nodes[k][u]*int(v==b)-nodes[k][v]*int(u==b) for u,v in bw.pairs)
            out.append((order[k:],eta))
    return out


def reachable(A,gens):
    axes=[(i,w) for i in range(5) for w in range(5) if w not in (i,A[i])]
    cols=[]
    for legs,eta in gens:
        z={}
        for i in legs: z.update(variation(A,i,eta))
        cols.append(tuple(z.get(a,0) for a in axes))
    piv=c.columns_basis(cols)
    out=set()
    for j,a in enumerate(axes):
        v=tuple(int(i==j) for i in range(15))
        if len(c.columns_basis(piv+[v]))==len(piv): out.add(a)
    return len(piv),out


def main():
    for name,h in PIN.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    global0=bw.incidence()
    hist,cert=bw.ranks(global0)
    anchor=(2,(1,3,3,2,0))
    def act(g,col):
        i,a=col; return g[i],tuple(g[a[g.index(j)]] for j in range(5))
    orbit={act(g,anchor) for g in permutations(range(5))}
    newhist,_=bw.ranks(global0+[{x:1} for x in orbit])
    rank=sum(t[2]*v for t,v in hist.items())
    aug=sum(t[2]*v for t,v in newhist.items())
    assert (rank,aug)==(5080,5120)
    print("global rank and anchored rank",rank,aug,"anchor orbit",len(orbit),flush=True)
    gs=generators(order,point)
    dims=Counter(); seen=Counter(); missing=[]
    for A in bw.bases:
        d,axes=reachable(A,gs)
        dims[d]+=1
        for i,w in axes: seen[i,A[:i]+(w,)+A[i+1:]]+=1
    for i in range(5):
        for A in bw.bases:
            if (i,A) not in seen: missing.append((i,A))
    print("independent variations per pure configuration",dims,"directly reachable",len(seen),
          "unreached",len(missing),"examples",missing[:4],flush=True)


if __name__=='__main__':
    main()
