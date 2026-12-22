"""All 256 states on every ordinary cubic leaf, with no bottom projection."""
from hashlib import sha256
from pathlib import Path
import bottom_supercut as b

HERE=Path(__file__).resolve().parent
PIN="8ebd689609d3272465c77dcc3a0466057ac08716ca902e9e3e42bcf21946901b"


def leaf(left,right):
    h=tuple(y-x for x,y in zip(left,right))
    cols=[x+y+z for x,y,z in zip(b.slash_columns(left),b.slash_columns(h),b.slash_columns(right))]
    rows=b.c.columns_basis(cols)
    assert len(rows)==24
    return rows


def analyze(order,point,t):
    mom=b.geometry(order,point,t)
    parts=[leaf(x,y) for x,y in zip(mom,mom[1:])]
    entries=[]
    for j,part in enumerate(parts):
        if j:
            total,excess=b.sew(total,part)
        else:
            total,excess=part,0
        leaves=[v[32:-32] for v in total]
        ends=[v[:32]+v[-32:] for v in total]
        k=j+1
        d=len(total)-len(b.c.columns_basis(ends))
        e=len(total)-len(b.c.columns_basis(leaves))
        assert 8*k-d==16-e
        entries.append((len(total),excess,d,e,2**(16-e)))
    return entries,total


if __name__=="__main__":
    assert sha256((HERE/"bottom_supercut.py").read_bytes()).hexdigest()==PIN
    for p in ((1,2,3,4,5,6),(1,1,1,1,1,1)):
        for t in (0,1):
            v,_=analyze(tuple(range(5)),p,t)
            print(p,t,v)

