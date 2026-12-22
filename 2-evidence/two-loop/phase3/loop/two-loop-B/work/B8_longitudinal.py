"""Continue both released ordinary cut directions rationally to the centered longitudinal chart."""
from B8_nine_plane_d9 import W, PACK, ZipFile, json, Q, sha256, fmpz_mat, mat_normal, inner
from flint import fmpq_mat
from pathlib import Path
from math import lcm, gcd
from functools import reduce

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def primitive(z):
    den=lcm(*(v.denominator for v in z))
    nums=[int(v*den) for v in z]
    div=reduce(gcd,nums)
    return [v//div for v in nums]

def run(data, e):
    g=data['geometries'][0]
    h=[[a+e*b for a,b in zip(x,y)] for x,y in zip(g['center'],g['hard_velocity'])]
    constraints=[[int(i==j)*h[i][k] for j in range(10) for k in range(5)] for i in range(10)]
    constraints += [[int(k==a) for j in range(10) for k in range(5)] for a in range(5)]
    C=fmpq_mat(constraints); ct=C.transpose(); gram=C*ct; det=gram.det()
    assert det>0
    base=[v for row in zip(sum(g['at_one_dual_a'],[]),sum(g['at_one_dual_b'],[])) for v in row]
    X=fmpq_mat(50,2,base); Y=X-ct*gram.solve(C*X)
    assert C*Y==fmpq_mat(15,2)
    if e==1:assert X==Y
    denom=int(Y.denom()) if hasattr(Y,'denom') else lcm(*(int(Y[i,j].q) for i in range(50) for j in range(2)))
    aa,bb=([[int(Y[5*i+k,j]*denom) for k in range(5)] for i in range(10)] for j in (0,1))
    zero=[]; ratios=set(); sing=[]; gram_hash=sha256(); slopes=[]
    for j,I in enumerate(data['cuts']):
        H=list(map(sum,zip(*(h[i] for i in I))))
        A=2*dot(H,map(sum,zip(*(aa[i] for i in I))))
        B=2*dot(H,map(sum,zip(*(bb[i] for i in I))))
        if e==1:assert [A,B]==g['slopes'][j]
        slopes.append((A,B))
        if A==B==0:
            zero.append(j)
            continue
        ratios.add(tuple(primitive([Q(A),Q(B)])) if B==0 else Q(A,B))
        v=[[B*x-A*y for x,y in zip(a,b)] for a,b in zip(aa,bb)]
        # An independent determinant of the actual external momenta, based only on pairings.
        T=fmpz_mat(h[:9])*fmpz_mat(v[:9]).transpose()
        gd=int((T+T.transpose()).det());gram_hash.update((str(gd)+'\n').encode())
        if gd==0:sing.append(j)
    if e:
        assert not zero and not sing and len(ratios)==501 and all(B for A,B in slopes)
    if e==0:assert zero==g['centered_slope_space']['identically_zero']
    return dict(epsilon=e,constraint_gram=str(det),slope_denominator=str(denom),zero_cut_slopes=zero,
                distinct_nonzero_roots=len(ratios),degenerate_external_grams=sing,external_gram_sha256=gram_hash.hexdigest())

def main():
    with ZipFile(PACK) as z:
        raw=z.read('d9-ordinary-cut-coverage.json');data=json.loads(raw)
    rows=[run(data,e) for e in (0,1,2)]
    dest=W/'B8-longitudinal.json'
    dest.write_text(json.dumps(dict(samples=rows,script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                        input_sha256=sha256(raw).hexdigest()),separators=(',',':'))+'\n')
    for r in rows:print(r['epsilon'],r['distinct_nonzero_roots'],len(r['degenerate_external_grams']),flush=True)
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
