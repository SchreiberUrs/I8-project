"""Independent checks for the marked table and the spin-connection/flux source."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations
from math import comb,factorial
from pathlib import Path
import integrated_source_lines as il
import integrated_torsion as it

ct,b,r,s=it.ct,it.b,it.r,it.s
HERE=Path(__file__).resolve().parent
PIN={"integrated_source_lines.py":"4dc9c7254a86ff0afbbe878213cb636e8d479ccaae5069db0caebca97dbb2cf0",
     "labelled-rarita.json":"bd1274709d1fe16a57bcf5cb6e00ace1bd0673016bbb2a33f63dbe49444f9a58",
     "labelled-marked.json":"2cda6a8f948e20dfca12b7157d139808756fc59b6b1df4eef69d715f9d204bf9"}


def bil(sp,indices,t):
    return ct.beta(sp,s.add(*((c,dict(r.blade(tuple(indices),k))) for k,c in t.items())))


def tensor_controls():
    # A mix of vector and normal slots; spinors of both parities.
    U=({1:2,64:-3,1024:1},{1:1,6:2,21:-3})
    W=({2:1,128:2,512:-1},{8:2,25:-1,26:1})
    (u,sp),(v,t)=U,W
    uval=lambda a:u.get(1<<r.dual(a),0)
    vval=lambda a:v.get(1<<r.dual(a),0)
    P=ct.exterior(u,v)
    V={1<<i:bil(sp,(r.dual(i),),t) for i in range(11)}
    D={1<<i|1<<j:bil(sp,(r.dual(i),r.dual(j)),t) for i,j in combinations(range(11),2)}
    flux=s.add((Q(1,4),ct.exterior(P,D)))
    def value(form,axes):
        mask,sg=b.wedge(tuple(r.dual(a) for a in axes))
        return sg*form.get(mask,0)
    def tors(c,a,b1):
        one=Q(1,4)*(uval(a)*vval(b1)-uval(b1)*vval(a))*bil(sp,(c,),t)
        five=-Q(1,8)*sum(x*y*(bil(sp,(a,b1,c,i.bit_length()-1,j.bit_length()-1),t)
                                  -bil(t,(a,b1,c,j.bit_length()-1,i.bit_length()-1),sp))
                           for i,x in u.items() for j,y in v.items())
        return one,five
    # The five-gamma term in the contorsion cancels the separate hatted connection term.
    for c in range(11):
        om=s.add((V.get(1<<r.dual(c),0),P),(1,ct.exterior(V,ct.ins(c,P))))
        for a,b1 in combinations(range(11),2):
            S=tors(c,a,b1); T=tors(a,b1,c); Z=tors(b1,c,a)
            expected=(sum(S)-sum(T)-sum(Z))/2+S[1]/2
            assert expected==value(om,(a,b1))/8
    for I in combinations(range(11),4):
        z=0
        for p in permutations(range(4)):
            a,bb,c,d=(I[j] for j in p)
            sg=(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
            z+=sg*(uval(a)*vval(d)*bil(sp,(bb,c),t)-vval(a)*uval(d)*bil(t,(bb,c),sp))
        assert Q(z,16)==value(flux,I)
    # Check Pauli transpose against explicit matrix coefficients, also with normal slots.
    read={3:Q(1),47:Q(-3),178:Q(2),330:Q(-5)}
    H={b.wedge((0,4,7,10))[0]:Q(3),b.wedge((4,5,6,8))[0]:Q(-1)}
    pull=ct.pull_vertex(read,H)
    for j in range(352):
        assert pull.get(j,0)==sum(a*c*read.get(k,0) for f,a in H.items() for k,c in r.vertex(b.items(f),j))


def grid_marked():
    # Test a derivative-marked 4-form source directly, before differentiating the spin map.
    # Coordinate H[225] is paired with the metric dual of the sorted blade 225.
    in4,metric_sign=b.lowered(225)
    z=0
    for k in range(1,7):
        for labels in combinations_with_replacement(range(6),k):
            point=tuple(labels.count(i) for i in range(6))
            total=0
            for o in il.orders:
                routed=r.cut.routed(o,point)
                nodes=[tuple((i,x) for i,x in enumerate(v) if x)+((10,1),) for v in routed]
                # The input in4 has boost two, output f4 x e0 has weight -5/2.
                # The resulting marked amplitude is exactly first order in q.
                for axis,x in nodes[5]:
                    for I,c in b.interior(axis,b.items(in4)):
                        total+=x*c*metric_sign*il.mixed(o,nodes,k,I).get(289,0)
            z+=(-1)**(6-k)*comb(11,6-k)*total
    assert Q(z,324**5*factorial(11))==Q(257,90720)


def main():
    for name,h in PIN.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    tensor_controls()
    print("full hatted connection, supercovariant flux, Pauli transpose checked",flush=True)
    grid_marked()
    print("degree-six integer grid on the complete labelled marked column: 257/90720",flush=True)


if __name__=='__main__':
    main()
