"""Compute the projective limiting charge relation and compare it to strict sewing."""
from hashlib import sha256
from pathlib import Path
import bottom_supercut as b

HERE=Path(__file__).resolve().parent
PIN="8ebd689609d3272465c77dcc3a0466057ac08716ca902e9e3e42bcf21946901b"


def symbol(rows):
    n=len(rows[0])-64
    weights=[3-m.bit_count() for m in range(32)]
    weights=weights+[0]*n+weights
    order=sorted(range(len(weights)),key=lambda j:weights[j])
    basis=b.c.columns_basis(tuple(v[j] for j in order) for v in rows)
    lifted=[]
    for v in basis:
        w=next(weights[j] for j,x in zip(order,v) if x)
        z=[0]*len(v)
        for j,x in zip(order,v):
            if weights[j]==w: z[j]=x
        lifted.append(tuple(z))
    assert len(b.c.columns_basis(lifted))==len(rows)
    return lifted,weights


def main():
    assert sha256((HERE/"bottom_supercut.py").read_bytes()).hexdigest()==PIN
    order=tuple(range(5))
    for point in ((1,2,3,4,5,6),(1,1,1,1,1,1),(3,1,4,1,5,9)):
        _,A=b.analyze(order,point,1)
        _,C=b.analyze(order,point,0)
        _,D=b.analyze(order,point,2)
        L,w=symbol(A)
        long=[b.geometry(order,point,t)[0][0] for t in (0,1,2)]
        def ends(j): return j<32 or j>=62
        images=[tuple(v*2**(k+2)*(long[2] if ends(j) else long[1])
                      for j,(v,k) in enumerate(zip(z,w))) for z in A]
        C=[tuple(v*(long[1] if ends(j) else long[0]) for j,v in enumerate(row)) for row in C]
        assert len(b.c.columns_basis(images+D))==31
        agree=62-len(b.c.columns_basis(L+C))
        print("point",point,"strict and limit intersection",agree,"limit ranks",b.ranks(L),flush=True)
        # End-only kernel should be exactly five copies of K on either side.
        mom=b.geometry(order,point,0)
        for p,side in ((mom[0],0),(mom[-1],1)):
            z=b.slash_columns(p)
            for i in (0,1,2,4,8,16):
                q=z[i]
                v=q+(0,)*62 if side==0 else (0,)*62+q
                assert len(b.c.columns_basis(L+[v]))==31


if __name__=="__main__": main()
