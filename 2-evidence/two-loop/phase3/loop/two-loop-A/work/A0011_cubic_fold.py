"""One actual aligned cubic as an exterior transfer on two full little doublets.
Its Fourier normalization is checked before differentiating the separate chiralities."""
from A0011_little_operator import rotate,spin,op,full,GEN,Q,Counter,sparse,controls,W,digest
from functools import cache
from itertools import combinations,product,permutations
from random import Random
from pathlib import Path
import json
def det(A):
    n=len(A)
    return sum((-1)**sum(x>y for k,x in enumerate(t) for y in t[k+1:])*__import__('math').prod(A[i][t[i]] for i in range(n)) for t in permutations(range(n)))
@cache
def local(m):
    sel=[i for i in range(4) if m>>i&1];d=len(sel)-1
    if d<0 or d>2:return {}
    rows=[[1,1,0],[-1,0,0],[0,0,1],[0,0,1]]
    return {sum(1<<i for i in r):v for r in combinations(range(2),d) if (v:=det([[rows[i][k] for k in (0,*[j+1 for j in r])] for i in sel]))}
@cache
def fuse(m,phase=True):
    src=[m>>(4*f)&15 for f in range(4)]
    ls=[local(q) for q in src]
    if not all(ls):return {}
    s=(-1)**sum((3-f)*(q.bit_count()-1) for f,q in enumerate(src)) if phase else 1
    return {sum(k<<(2*f) for f,(k,v) in enumerate(row)):s*__import__('math').prod(z[1] for z in row) for row in product(*[d.items() for d in ls])}
def compose(a,lookup):
    out=Counter()
    for k,v in a.items():
        for z,w in lookup(k).items():out[z]+=v*w
    return sparse(out)
def test(m,phase):
    a=compose(fuse(m,phase),lambda k:rotate(2,k))
    b=compose(rotate(4,m),lambda k:fuse(k,phase))
    if not a and not b:return None
    if not a or a.keys()!=b.keys():return 'support'
    h=next(iter(a));v=a[h]/b[h]
    return str(v) if all(a[k]==v*b[k] for k in a) else 'not scalar'
def main():
    controls();g=Random(123789);ts=[sum(q<<(4*f) for f,q in enumerate(g.choices([1,2,4,8,3,5,6,7,9,10,11,12,13,14],k=4))) for _ in range(350)]
    return {str(p):dict(Counter(str(test(m,p)) for m in ts)) for p in (False,True)}
if __name__=='__main__':print(json.dumps(main()))
