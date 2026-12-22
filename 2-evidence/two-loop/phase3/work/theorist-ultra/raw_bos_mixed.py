"""Exact tests of the field-endpoint reduction in bosonic and mixed critical paths."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations
from pathlib import Path
import raw_bottom_cut as rb
import integrated_source_lines as v

HERE=Path(__file__).resolve().parent
PINS={"raw_bottom_cut.py":"319fb9aa3a9b0d97d102a5af4ce3f04e7e0116bf2a3c53ef4e8b769eef2ce4ab",
      "integrated_source_lines.py":"4dc9c7254a86ff0afbbe878213cb636e8d479ccaae5069db0caebca97dbb2cf0"}
b,r,pf=v.b,v.r,v.pf
axes=range(11)
bos=[b.wedge(u)[0] for u in combinations(axes,3)]+[b.sym(*u) for u in combinations_with_replacement(axes,2)]


def weight(k):
    return sum(map(pf.vw,b.items(k) if k>0 else b.sym_indices(k)))


def bottom(z,p):
    if not z: return True
    if any(k<0 or any(i not in range(5,10) for i in b.items(k)) for k in z): return False
    test=defaultdict(int)
    for k,c in z.items():
        for i,a in enumerate(p):
            for sub,sg in b.interior(i,b.items(k)): test[sub]+=c*a*sg
    return not r.clean(test)


def boscut(o,forms,nodes,k):
    z={(k,0):1}
    for j in range(4,-1,-1):
        z=b.act(z,b.wedge(forms[o[j]])[0],nodes[j],nodes[j+1])
    out=defaultdict(int)
    for (k,cs),a in z.items(): out[k]+=(-1)**cs*a
    return r.clean(out)


def inspect(o,polar,mixed=False):
    nodes=r.cut.routed(o,rb.point)
    d=sum(rb.point)
    P=[tuple(n)+(0,)*5+(1,) for n in nodes]
    sparse=[tuple((i,x) for i,x in enumerate(n) if x) for n in P]
    rows=[{},{}]
    forms=r.forms_for(polar)
    for k in bos:
        w=weight(k)
        if w<(1 if mixed else 2): continue
        raw=v.mixed(o,sparse,d,k) if mixed else boscut(o,forms,P,k)
        for j in (0,1):
            if mixed:
                z={i:c for i,c in raw.items() if 2*w-pf.twice_rs_weight(i)==9+2*j}
            else:
                z={i:c for i,c in raw.items() if w-weight(i)==5+j}
            if z: rows[j][k]=z
    assert not rows[0],(o,polar,"nonzero order zero",rows[0])
    M=rows[1]
    assert not any(k<0 for k in M),(o,polar,"incoming graviton")
    assert all((rb.bottom if mixed else bottom)(z,nodes[0]) for z in M.values()),(o,polar,"outgoing")
    right=defaultdict(dict)
    for k,z in M.items():
        m,sg=b.lowered(k)
        for i,c in z.items(): right[i][m]=sg*c
    assert all(bottom(z,nodes[-1]) for z in right.values()),(o,polar,"right")
    return sum(len(z) for z in M.values())


if __name__=="__main__":
    import sys
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    os=list(permutations(range(5)))
    if "--survey" not in sys.argv: os=os[:2]+os[-2:]
    cyclic=(1,2,3,4,0)
    for mixed in (False,True):
        print("mixed",mixed,"support counts",Counter(inspect(o,cyclic,mixed) for o in os),flush=True)

