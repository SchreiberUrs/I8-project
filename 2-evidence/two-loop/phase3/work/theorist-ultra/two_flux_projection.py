"""Two ordinary form insertions send any raw bosonic end state to the free field shell."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from hashlib import sha256
from pathlib import Path
import filtered_rarita as filt
import rotated_physical_cut as rot
v,p,ct,r,B=rot.v,rot.p,rot.ct,rot.r,rot.B
s=v.s
HERE=Path(__file__).resolve().parent
PINS={"filtered_rarita.py":"1a13beced8664b666053c1a63646744849905b9b3b297c72bf15759a9985d7ef",
      "rotated_physical_cut.py":"43814d47033f6722c56b57d0234ad85cda19aeb9413d15ca320b752c0d3e0957"}
allC=[B.wedge(I)[0] for I in combinations(range(11),3)]
allH=[B.sym(*I) for I in combinations_with_replacement(range(11),2)]


def metric_rows(H):
    for k,c in H.items():
        if k>=0: continue
        i,j=B.sym_indices(k)
        yield i,j,c
        if i!=j: yield j,i,c


def tr(H): return sum(c for i,j,c in metric_rows(H) if i==r.dual(j))


def gauge_defects(z,p):
    trace=tr(z)
    h=defaultdict(Q,{i:-c*trace/2 for i,c in enumerate(p) if c})
    C=defaultdict(Q)
    for i,j,c in metric_rows(z): h[j]+=p[r.dual(i)]*c
    for k,c in z.items():
        if k<0: continue
        for i,a in enumerate(p):
            if a:
                for l,d in B.interior(i,B.items(k)): C[l]+=a*c*d
    return r.clean(h),r.clean(C)


def physical(z,p):
    assert gauge_defects(z,p)==({},{})
    i,sf=filt.ref(p)
    # Screen projector I-p tensor f-flat-f tensor p-flat on each vector.
    def axis(a):
        out=defaultdict(Q,{a:1})
        if a==i:
            for j,c in enumerate(p): out[j]-=sf*c
        out[5+i]-=sf*p[r.dual(a)]
        return r.clean(out)
    axes=[axis(a) for a in range(11)]
    out=defaultdict(Q)
    for a,b,c in metric_rows(z):
        for i,u in axes[a].items():
            for j,v in axes[b].items():
                if i<=j: out[B.sym(i,j)]+=c*u*v
    for k,c in z.items():
        if k<0: continue
        term={0:c}
        for a in B.items(k):
            term=ct.exterior(term,{1<<i:u for i,u in axes[a].items()})
        for j,u in term.items(): out[j]+=u
    return r.clean(out)


def N(z,inverse=False):
    # The inverse on the symmetric field is (I-eta tr/2)/2; forms have the identity.
    scale=Q(1,2) if inverse else Q(2)
    zz={k:(c if k>0 else c*scale) for k,c in z.items()}
    t=-tr(z)*scale/(2 if inverse else 9)
    for i,j in B.metric:
        k=B.sym(i,j); zz[k]=zz.get(k,0)+t
    return r.clean(zz)


def pair(a,b):
    ans=0
    for k,x in a.items():
        if k>0:
            j,c=B.lowered(k); ans+=x*c*b.get(j,0)
        else:
            i,j=B.sym_indices(k)
            ans+=x*b.get(B.sym(r.dual(i),r.dual(j)),0)*(1+int(i!=j))
    return ans


def waves(t):
    ps,_=s.waves(p.order,p.point,Q(t))
    M=rot.skew(((0,1,1),(0,3,-1),(1,2,2),(2,4,1),(3,4,1)))
    N=rot.skew(((0,4,1),(0,3,2),(1,4,2),(1,3,-1),(2,3,-3)))
    fs=[]
    for j in range(5):
        T=tuple(5+i for i in range(5) if i not in (j,p.seed[j]))
        C={B.wedge(T)[0]:Q(1)}
        h=tuple(y-x for x,y in zip(ps[j],ps[j+1]))
        C=rot.transport(ct.rotate(C,(M,N,N,M,N)[j]),j,h)
        fs.append(s.derivative(h,C,1))
    return ps,fs


def negative(p): return tuple(-c for c in p)


def forward(z,ps,fs,steps):
    for j in steps: z=s.bos(z,fs[j],ps[j],ps[j+1])
    return z


def backward(z,ps,fs,steps):
    for j in steps: z=s.bos(z,fs[j],negative(ps[j+1]),negative(ps[j]))
    return z


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    for t in (1,-1):
        ps,fs=waves(t)
        bad=0
        for k in allC+allH:
            Y={k:Q(1)}
            z=forward(Y,ps,fs,(4,))
            d=gauge_defects(z,ps[4]); bad+=bool(d[0])
            assert not d[1]
            assert gauge_defects(forward(z,ps,fs,(3,)),ps[3])==({},{})
        A={k:Q((k*13+3)%9-4) for k in allC+allH}
        D={k:Q((k*37-1)%11-5) for k in allC+allH}
        full=pair(A,forward(N(D),ps,fs,(4,3,2,1,0)))
        J=physical(forward(N(D),ps,fs,(4,3)),ps[3])
        K=physical(backward(N(A),ps,fs,(0,1)),negative(ps[2]))
        middle=pair(N(K,True),forward(J,ps,fs,(2,)))
        assert full==middle,(full,middle)
        print(t,"one-step metric-defect columns",bad,"full and projected interior",full,flush=True)

