"""A nonsingular two-flag measurement of the 3210 modular annihilator.
The identity between evaluations and coefficient extraction is rational."""
from A0010_residual import flags,W,P,read,controls
from itertools import combinations
import json

def main():
    controls()
    U=[[(3,1),(1,4),(1,-2),(2,-1)],[(2,1),(1,4),(3,-4),(3,-1)]]
    for u in U:
        for v,w in combinations([*u,(1,0),(0,1),(-1,-1)],2):
            assert v[0]*w[1]!=v[1]*w[0]
    rows=[flags(u) for u in U]
    comb=[9*x-7*y for x,y in zip(*rows)]
    assert comb==[2520,2520,2520,0]
    z=read(W/'A0010-joint-final.json')
    last=z['row_labels'].index('3330 normalized')
    lower=[(2*x+y-4*q)%P for x,y,q in zip(z['rows'][0],z['rows'][1],z['rows'][last])]
    ref=read(W.parents[1]/'two-loop-B/work/B6-3321-GX-result-flag0.json')
    b=ref['normalized']
    a=read(W/'A0010-3330-reference-0.json')['normalized_ordered']
    wall=read(W/'A0010-topwall.json')[0]['normalized_oriented_mod_65537']
    top=(a[0]+a[1]+wall)%P
    assert b==[88,(-320)%P] and top==(-36)%P
    assert not any(lower) and (2*b[0]+b[1]-4*top)%P==0
    return dict(soft_order=['k0','k3','k2','k1'],regular_right=U,invariant_rows=rows,
                integer_weights=[9,-7],functional=comb,mixed_homogeneous_mod_p=lower,
                mixed_fixed_signed=[88,-320,-36],mixed_fixed_mod_p=0)
if __name__=='__main__':print(json.dumps(main(),indent=2))

