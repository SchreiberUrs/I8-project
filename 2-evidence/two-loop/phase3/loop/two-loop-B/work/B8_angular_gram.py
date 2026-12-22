"""Exact angular Gram divisor of the regular D9 two-parameter chart and all ordinary cut roots."""
from B8_nine_plane_d9 import W, PACK, ZipFile, json, sha256, fmpz_mat, inner
from flint import fmpz_poly,fmpq_mat
from pathlib import Path
from math import gcd

def main():
    with ZipFile(PACK) as z:
        raw=z.read('d9-ordinary-cut-coverage.json');g=json.loads(raw)['geometries'][0]
    h=[[x+y for x,y in zip(a,b)] for a,b in zip(g['center'],g['hard_velocity'])]
    a,b=g['at_one_dual_a'],g['at_one_dual_b']
    H=fmpz_mat(h[:9]);A=H*fmpz_mat(a[:9]).transpose();B=H*fmpz_mat(b[:9]).transpose()
    A+=A.transpose(); B+=B.transpose()
    grid=list(range(10))
    samples=[int((A+i*B).det()) for i in grid]
    c=fmpq_mat([[i**j for j in grid] for i in grid]).solve(fmpq_mat([[v] for v in samples]))
    coeff=[int(c[j,0]) for j in grid];d=gcd(*coeff)
    if coeff[-1]<0:d=-d
    assert all(c[j,0]==coeff[j] for j in grid)
    p=fmpz_poly([x//d for x in coeff])
    assert p.degree()==9 and int(B.det())==d*int(p[9])
    for i in (-7,0,1,2,11,17):
        v=[[x+i*y for x,y in zip(a1,b1)] for a1,b1 in zip(a,b)]
        M=[x+y for x,y in zip(v[:9],h[:9])]
        n=[(-1)**j*int(fmpz_mat([r[:j]+r[j+1:] for r in M]).det()) for j in range(10)]
        assert -inner(n,n)==d*int(p(i))==int((A+i*B).det())
    assert p.gcd(p.derivative()).degree()==0
    cont,factors=p.factor()
    cuts=[]
    for sa,sb in g['slopes']:
        assert sb
        val=sum(int(p[j])*(-sa)**j*sb**(9-j) for j in grid)
        assert val
        cuts.append(str(val))
    dest=W/'B8-angular-gram.json'
    dest.write_text(json.dumps(dict(primitive_coefficients=list(map(str,p.coeffs())),content=str(d),
          factorization=[dict(coefficients=list(map(str,u.coeffs())),multiplicity=n) for u,n in factors],
          simple_degree=p.degree(),discriminant_resultant=str(p.resultant(p.derivative())),
          all_cut_numerators_nonzero=len(cuts),cut_numerator_sha256=sha256('\n'.join(cuts).encode()).hexdigest(),
          input_sha256=sha256(raw).hexdigest(),script_sha256=sha256(Path(__file__).read_bytes()).hexdigest()),
          separators=(',',':'))+'\n')
    print('degree',p.degree(),'factor degrees',[(u.degree(),n) for u,n in factors],len(cuts),'ordinary roots avoided',flush=True)
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
