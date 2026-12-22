"""Rank witnesses for a physical Rarita-Schwinger transfer with five bottom fluxes."""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import rs_null_flux as r

HERE=Path(__file__).resolve().parent
PIN="24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34"
forms=r.forms_for((1,2,3,4,0))
order=tuple(range(5))
point=(1,2,3,4,5,6)


def ff(c,p):
    return (c.numerator*pow(c.denominator,-1,p))%p


def assemble(terms,p):
    out={}
    for a,z in terms:
        for i,c in z:
            val=(out.get(i,0)+a*c)%p
            if val:
                out[i]=val
            else:
                out.pop(i,None)
    return out


def row_reduce(col,piv,p):
    for row,vec in piv.items():
        if row in col:
            col=assemble(((1,col.items()),(-col[row],vec.items())),p)
    if col:
        row=min(col)
        inv=pow(col[row],-1,p)
        piv[row]={i:c*inv%p for i,c in col.items()}
        return row


def physical_rank(t,p):
    nodes=[r.cut.scale(Q(1,sum(point)),z) for z in r.cut.routed(order,point)]
    dual=r.cut.smoothing(r.cut.basis,nodes)
    mom=[tuple(ff(c,p) for c in (*a,*(t*t*u for u in b),t)) for a,b in zip(nodes,dual)]
    @lru_cache(maxsize=None)
    def pole(pos,j):
        return tuple(assemble(((h,r.prop(i,j)) for i,h in enumerate(mom[pos]) if h),p).items())
    @lru_cache(maxsize=None)
    def interaction(pos,j):
        diff=[(a-b)%p for a,b in zip(mom[pos],mom[pos-1])]
        return tuple(assemble(((h,r.vertex((i,)+forms[pos-1][1:],j))
                               for i,h in enumerate(diff) if h),p).items())
    def transmit(state):
        for pos in range(5,-1,-1):
            state=assemble(((h,pole(pos,j)) for j,h in state.items()),p)
            if pos:
                state=assemble(((h,interaction(pos,j)) for j,h in state.items()),p)
        # Quotient p_0 times an arbitrary spinor; f0 is a valid gauge functional.
        vector=mom[0]
        scale=pow(vector[0],-1,p)
        corr=tuple((32*v+m,-c*scale*a) for m,c in state.items() if m<32
                   for v,a in enumerate(vector) if a)
        return assemble(((1,state.items()),(1,corr)),p)
    right=mom[5]
    denom=pow(right[0],-1,p)
    piv={}
    witnesses=[]
    for v in range(11):
        if v==5:
            continue
        for m in range(32):
            src=assemble(((1,((32*v+m,1),)),(-right[r.dual(v)]*denom,((160+m,1),))),p)
            row=row_reduce(transmit(src),piv,p)
            if row is not None:
                witnesses.append((v,m,row))
    return witnesses


def main():
    assert sha256((HERE/'rs_null_flux.py').read_bytes()).hexdigest()==PIN
    # Each monomial contraction has disjoint nonzero output masks for distinct inputs.
    # The following is therefore a kernel computation, not just a basis-state survey.
    common=[m for m in range(32) if all(not r.blade(f,m) and
            all(not r.blade(sub,m) for v in range(11) for _,sub in r.contraction(v,f)) for f in forms)]
    assert common==[0,1,2,4,8,16]
    for t,p in ((1,1009),(-1,1009),(0,1009),(2,1009),(1,1013)):
        wit=physical_rank(t,p)
        print("t, prime, rank, witnesses",t,p,len(wit),wit,flush=True)


if __name__=='__main__':
    main()
