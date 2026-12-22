"""Physical pentagon controls and two-loop graph families for A4.1."""
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
import hashlib
import json
import physical_gravitino_cut as c

WORK=Path(__file__).resolve().parent


def closure_tests():
    ps,ks=c.momenta(c.vector({2:3,7:5}))
    refs=[next(q for q in ps if c.dot(q,k)) for k in ks]
    vertices=[c.pauli(p,w) for p,w in zip(ps,c.POLS)]
    forward=c.cut(ps,ks,refs,vertices)
    # Start at line 0, pass backwards through vertices 4,3,2,1,0.
    order=(0,4,3,2,1)
    reversed_ks=[tuple(-u for u in ks[i]) for i in order]
    reverse=c.cut(ps,reversed_ks,[refs[i] for i in order],[vertices[(i-1)%5] for i in order])
    ranks=[c.cut_projector(k,q)[0].rank() for k,q in zip(ks,refs)]
    gram=c.fmpz_mat([[c.dot(p,q) for p in ps[:4]] for q in ps[:4]])
    assert forward==reverse==16307453952 and ranks==[128]*5
    assert gram.det()!=0
    return dict(forward=str(forward),reversed=str(reverse),state_ranks=ranks,
                external_gram=str(gram.det()))


def families():
    data={}
    for n in range(2,12):
        r=n-2
        open_path=factorial(r)*comb(r+4,4)
        r=n-1
        # Endpoint swap fixes empty C-adjacent paths and at most one labelled
        # graviton on each of the other two independently reversed paths.
        fixed={0:1,1:2,2:2}.get(r,0)
        closed=(factorial(r)*comb(r+3,3)+fixed)//2
        data[n]=dict(open_kinetic_theta=open_path,one_Pauli_closed_theta=closed)
    return data


def kinetic_test():
    # A minimal 2x2 block: K=a*Z+b*X, P=(1+Z)/2. P K Q G P=b^2/K^2 * P.
    a,b=3,4
    P=c.fmpz_mat([[1,0],[0,0]])
    Q=c.fmpz_mat([[0,0],[0,1]])
    K=c.fmpz_mat([[a,b],[b,-a]])
    out=P*K*Q*K*P
    assert out==b*b*P
    return str(F(b*b,a*a+b*b))


def main():
    result=dict(pentagon=closure_tests(),families=families(),open_block=kinetic_test())
    b=WORK.parents[1]/'two-loop-B'
    paths=[WORK/'physical_gravitino_cut.py',Path(__file__),WORK/'A0003-pentagon.json',
           WORK/'A0002-exact.json',WORK/'A0001-exact.json']
    paths.extend(b/'outbox'/s for s in ['NOTE-B-0003-1.md','NOTE-B-0003-2.md',
                    'NOTE-B-0003-3.md','NOTE-B-0003-4.md','NOTE-B-0003-5.md',
                    'REPORT-B-0002.md','REPORT-B-0003.md'])
    result['sha256']={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    assert F(71165952000,442368)==160875
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
