"""Reconstruct any conserved ambient polynomial tensor test with <=9 independent momenta from the same H9.
All computations live in Q[u]/(u^(D+1)). Include Spin(11) action on tester and dual tester.
"""
from B8_nine_plane_d9 import W, PACK, ZipFile, json, sha256
from flint import fmpq, fmpq_mat as Mat
from random import Random
from pathlib import Path

def axis(n,j):
    return Mat(n,1,[int(i==j) for i in range(n)])

def eye(n):
    return Mat([[int(i==j) for j in range(n)] for i in range(n)])

def join(columns):
    return Mat([[v[i,0] for v in columns] for i in range(columns[0].nrows())])

def column(M,j):
    return Mat(M.nrows(),1,[M[i,j] for i in range(M.nrows())])

def series(x,D):
    return [x]+[0*x for _ in range(D)]

E=[axis(11,j) for j in range(11)]
H=E[:4]+E[5:9]+[E[4]-E[9]]
dual=E[5:9]+E[:4]+[(E[9]-E[4])/2]
J=join(E[5:10]+E[:5]+[E[10]])
norm=E[4]+E[9]

def gamma(v):
    M=Mat(32,32)
    for k in range(32):
        M[k,k]=(-1)**k.bit_count()*v[10,0]
        for j in range(5):
            bit=1<<j
            sign=(-1)**((k&(bit-1)).bit_count())
            M[k^bit,k]=sign*(2*v[j,0] if k&bit else v[5+j,0])
    return M

def exp_action(jets,X,r):
    # Ascending exponential coefficient, descending source index, in the truncated ring.
    D=len(jets)-1
    for j in range(D-r,-1,-1):
        term=jets[j]
        for n in range(1,(D-j)//r+1):
            term=(X*term)/n
            jets[j+n*r]+=term

def plane_chart(P,D,spinor,cospinor,vectors):
    k=P.ncols()
    A=join(H[:k])
    q=series(A,D)
    q[1]=P-A
    psi=series(spinor,D)
    chi=series(cospinor.transpose(),D)
    V=series(vectors,D)
    for r in range(1,D+1):
        X=Mat(11,11);B=Mat(32,32)
        for i in range(k):
            v=column(q[r],i)
            y=norm*((norm.transpose()*J*v)[0,0]/2)+E[10]*v[10,0]
            a=dual[i]
            X+=(a*y.transpose()-y*a.transpose())*J
            B+=gamma(a)*gamma(y)/2
        assert X.transpose()*J+J*X==Mat(11,11)
        assert all(B*gamma(a)-gamma(a)*B==gamma(X*a) for a in E)
        exp_action(q,X,r)
        exp_action(V,X,r)
        exp_action(psi,B,r)
        exp_action(chi,-B.transpose(),r)
        assert norm.transpose()*J*q[r]==Mat(1,k) and E[10].transpose()*q[r]==Mat(1,k)
    return q,psi,[z.transpose() for z in chi],V

def prod(a,b):
    return [sum((a[i]*b[j-i] for i in range(j+1)),fmpq(0)) for j in range(len(a))]

def pairing(q,i,V,j):
    D=len(q)-1
    return [sum((column(q[t],i).transpose()*J*column(V[n-t],j))[0,0] for t in range(n+1)) for n in range(D+1)]

def run(tag, points,D,seed):
    rng=Random(seed)
    random_column=lambda n: Mat(n,1,[rng.randrange(-2,3) for i in range(n)])
    P=join(points)
    v=join([random_column(11),random_column(11)])
    s=random_column(32);c=random_column(32).transpose()
    q,psi,chi,V=plane_chart(P,D,s,c,v)
    # Calibrate the truncated reconstruction on a spin-sensitive covariant scalar polynomial.
    # A physical tensor test is multilinear in its external testers; repeated vector testers
    # here stand for repeated tensor factors of the same tester.
    gg=[gamma(column(Q,0)) for Q in q]
    spin=[sum((chi[i]*gg[j]*psi[n-i-j])[0,0] for i in range(n+1) for j in range(n+1-i)) for n in range(D+1)]
    t=pairing(q,1,V,0)
    b=pairing(q,2,V,1)
    value=spin[:]
    for i in range(D-1):
        value=prod(value,t if i%2==0 else b)
    V1=(column(P,1).transpose()*J*column(v,0))[0,0]
    V2=(column(P,2).transpose()*J*column(v,1))[0,0]
    expected=(c*gamma(points[0])*s)[0,0]*V1**(D//2)*V2**((D-1)//2)
    assert sum(value)==expected and expected
    # Check the application on every coefficient of the full (not necessarily homogeneous) chart scalar.
    directq=series(join(H[:len(points)]),D)
    directq[1]=P-directq[0]
    sv=series(v,D);dt=pairing(directq,1,sv,0);db=pairing(directq,2,sv,1)
    dvalue=[(c*gamma(column(Q,0))*s)[0,0] for Q in directq]
    for i in range(D-1):
        dvalue=prod(dvalue,dt if i%2==0 else db)
    assert value==dvalue
    return dict(case=tag,degree=D,independent_slots=len(points),external_rank=P.rank(),
                exact_value=str(expected),reconstructed_scalar_coefficients=[str(x) for x in value])

def main():
    rng=Random(514978)
    with ZipFile(PACK) as z:
        raw=z.read('d9-ordinary-cut-coverage.json');g=json.loads(raw)['geometries'][0]
    regular=[Mat(11,1,[rng.randrange(-2,3) for i in range(11)]) for j in range(9)]
    centered=[Mat(11,1,p+[0]*6) for p in g['center'][:9]]
    cases=[run('generic eleven-dimensional tensor test',regular,21,1938),
           run('rank-five isotropic released center',centered,11,537)]
    dest=W/'B8-plane-reconstruct.json'
    dest.write_text(json.dumps(dict(cases=cases,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
        ordinary_chart_sha256=sha256(raw).hexdigest()),separators=(',',':'))+'\n')
    for x in cases:print(x['case'],x['degree'],x['external_rank'],x['exact_value'],flush=True)
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':
    main()
