"""Independent polynomial-minor formula and direct Fock check of the retained ordinary pole block."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import permutations
from math import prod
from hashlib import sha256
from zipfile import ZipFile
import json
from B8_nine_plane_d9 import W,PACK
from flint import fmpq_poly,fmpq
T=fmpq_poly([0,1])
def F(x):return fmpq_poly([fmpq(str(x))])
def det(a):
    n=len(a)
    return sum(((-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])*
                prod(a[i][p[i]] for i in range(n)) for p in permutations(range(n))),F(0))
def word(m):
    c=1
    for j in (0,3,2,1,0,0):
        c*=(-1)**((m&((1<<j)-1)).bit_count())*(2 if m>>j&1 else 1)
        m^=1<<j
    return m,c
def spin_read(i,j):
    m,c=word(j)
    if m^i!=31:return 0
    li=[a for a in range(5) if i>>a&1]
    r=c*(-1)**(len(li)*(len(li)+1)//2)
    return r*(-1)**sum(b<a for a in li for b in range(5) if m>>b&1)
def main():
    inp=W/'B9-pole-circuit.json';s=json.loads(inp.read_bytes())
    y=Q(json.loads((W/'B9-weighted-fixed.json').read_bytes())['independent_tensor_sum'])
    with ZipFile(PACK) as z:d=json.loads(z.read('d9-mixed-result.json'))
    A=Q(d['physical_value'])
    assert A==Q(s['source']) and y==Q(s['mixed_boundary'])
    B=spin_read(0,16)-spin_read(16,0)
    h=-Q(1,2)*15*(4*4)**3*4*B
    t=-Q(180**10,2);assert h==Q(s['raw_fixture']['mixed_pole']) and t==Q(s['raw_fixture']['all_scalar_pole'])
    M=[[y,2*y,0]];N=[[h,2*h,0],[t,-t,0],[h+t,2*h-t,0]]
    G=[[F(M[0][i]*M[0][j])+T*F(sum(r[i]*r[j] for r in N))+(T*T if i==j else F(0))
        for j in range(3)] for i in range(3)]
    D=det(G);k=next(i for i,a in enumerate(D.coeffs()) if a)
    assert k==3
    rhs=[F(x*A) for x in M[0]];vals=[]
    for r in N:
        b=-det([u+[v] for u,v in zip(G,rhs)]+[[F(x) for x in r]+[F(0)]])
        assert all(not b[i] for i in range(k))
        vals.append(Q(str(b[k]/D[k])))
    v=h*A/y
    assert vals==[v,-v/2,v/2]
    lex=list(map(Q,s['z']));assert lex==[0,0,v]
    assert vals[1]==vals[2]-v
    path=W/'B9-pole-recheck.json'
    path.write_text(json.dumps(dict(gram_leading_order=k,euclidean_minimum=list(map(str,vals)),
        changed_pole_row='sum of first two independent testers',mixed_minor_mod1009=(v.numerator*pow(v.denominator,-1,1009))%1009,
        input_hashes={z.name:sha256(z.read_bytes()).hexdigest() for z in
        (Path(__file__),inp,PACK,W/'B9-weighted-fixed.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(k,B,h,sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
