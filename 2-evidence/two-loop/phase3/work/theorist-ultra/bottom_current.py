"""Evaluate and integrate arbitrary canonical bottom states via the stored polynomial Pfaffian."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,permutations,product
from pathlib import Path
import symbolic_pfaffian as sym
import integrated_source_lines as integ

v,p=sym.v,sym.p
B,r,ct=v.B,v.r,v.ct
HERE=Path(__file__).resolve().parent
PINS={"seven-pfaffian.json":"5c38029bb91b091325709e063399b41c2fbbade6dcf50fe95e66e3ac1e3af7ae",
      "symbolic_pfaffian.py":"77fc49e0e24c89821de95b1b33d224da3089af836a43ad01ff9882fd51d90da2",
      "integrated_source_lines.py":"4dc9c7254a86ff0afbbe878213cb636e8d479ccaae5069db0caebca97dbb2cf0"}
orders=tuple(permutations(range(5)))


def occupations(x):
    out=[]
    for leg in range(7):
        if leg in (0,6):
            a=1 if leg==0 else 4
            pp=x[0] if leg==0 else 1+x[0]
            c=[uv for uv in v.pairs if a in uv]
            def act(uv,odd,k): return v.upper(uv,odd,k,pp,1 if leg==0 else -1)
        else:
            i=leg-1
            a=p.seed[i]
            c=[uv for uv in p.pairs(i) if a not in uv]
            def act(uv,odd,k): return p.action(i,uv,odd,k)
        local={}
        for m in range(8):
            k=a; val=1; odd=False
            for j in (2,1,0):
                if (1<<j)&m:
                    k,z=act(c[j],odd,k)
                    odd=not odd; val*=z
            local[odd,k]=(m<<(3*leg),val)
        out.append(local)
    return out


def chart(table,point):
    x=sym.abscissa(point); unit=sym.seed(x)
    nonzero=sym.eval_table(table,x)
    P=[[0]*21 for _ in range(21)]
    for (i,j),z in zip(sym.pairs,nonzero):
        if z: P[i][j]=z/unit
    local=occupations(x)
    @lru_cache(maxsize=None)
    def pf(mask):
        if not mask: return 1
        if mask.bit_count()%2: return 0
        low=mask&-mask; i=low.bit_length()-1; rest=z=mask-low
        total=0; sg=1
        while z:
            bit=z&-z; c=P[i][bit.bit_length()-1]
            if c: total+=sg*c*pf(rest^bit)
            z-=bit; sg=-sg
        return total
    def value(L,inputs,R):
        mask=0; norm=Q(1)
        for s,m in zip((L,)+inputs+(R,),local):
            k,c=m[s]
            mask|=k; norm*=c
        return unit*pf(mask)/norm*(-1 if L[0] else 1)
    return x,value


def trial(source,a,rev):
    # The five longitudinal indices of the source are in the original labelled frame.
    def screen(j):
        if j: return ((j,1),)
        return tuple((i,-a[i]/a[0]) for i in v.U)
    if source[0]=="C":
        terms=defaultdict(Q)
        for row in product(*(screen(rev[i]) for i in source[1])):
            axes,c=zip(*row); mask,sg=B.wedge(axes)
            if sg:
                missing=next(i for i in v.U if not mask&(1<<i))
                terms[False,missing]+=sg*sym.prod(c)
        return terms
    _,u,spin=source
    y=tuple(rev[i] for i in spin)
    rem=next(i for i in range(5) if i not in y)
    beta=a[rem]*B.wedge(y+(rem,))[1]
    return {(True,i):beta*c for i,c in screen(rev[u])}


@lru_cache(maxsize=None)
def transform(order,leaves,ends):
    rev=tuple(order.index(i) for i in range(5))
    seq=[]; odd=[]; sg=1
    for i in order:
        ferm,a=leaves[i]
        if ferm: odd.append(i)
        else:
            support=tuple(rev[j] for j in range(5) if j not in (i,a))
            sg*=B.wedge(support)[1]
        seq.append((ferm,rev[a]))
    sg*=(-1)**sum(i>j for k,i in enumerate(odd) for j in odd[k+1:])
    spin=len(odd)+ends
    assert spin%2==0
    sg*=B.wedge(order)[1]**(spin//2)
    return rev,tuple(seq),sg


def read(x,value,o,leaves,L,R):
    rev,seq,sg=transform(o,leaves,int(L[0]=="S")+int(R[0]=="S"))
    A=trial(L,x,rev)
    D=trial(R,tuple(z+1 for z in x),rev)
    return sg*sum(c*d*value(i,seq,j) for i,c in A.items() if c for j,d in D.items() if d)


def main():
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    pure=tuple((False,a) for a in p.seed)
    mix=pure[:-1]+((True,2),)
    tests=((pure,("C",(2,3,4)),("C",(0,1,2))),
           (pure,("S",4,(1,2,3,4)),("S",1,(0,1,2,3))),
           (mix,("S",4,(1,2,3,4)),("C",(0,1,2))))
    totals=[0]*3; counts=[[0]*120 for _ in tests]; first=[0]*3
    table=sym.load()
    for point,w in r.cut.quadrature():
        x,val=chart(table,point)
        for i,o in enumerate(orders):
            for n,ts in enumerate(tests):
                y=read(x,val,o,*ts)
                counts[n][i]+=w*y
                totals[n]+=w*y
                if i==0: first[n]+=w*y
    print("ordered",first,"all orders",totals,"nonzero orders",
          [sum(bool(x) for x in z) for z in counts],flush=True)
    assert totals==[-Q(53,2520),Q(24448,945*1024),Q(31,4320)]
    assert first[1]==Q(5504,2835*1024)


if __name__=="__main__": main()

