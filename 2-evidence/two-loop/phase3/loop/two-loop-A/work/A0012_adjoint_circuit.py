"""Finite rational CHI9 transposed circuit. D columns are all boundary
responses followed by the classical response. Pivots are ordered over Q.
The reduced executable example uses real released graph directions.
"""
from A0012_graph_adjoint import TRACK,CERT,verify_detector_support,loadzip,np,fmpq_mat,fmpz_mat,ZipFile
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import islice
import gzip,json
def simplex(v,d):
    if not v:yield ();return
    for a in range(d+1):
        for tails in simplex(v-1,d-a):yield (a,)+tails
def lower_points(base,degree):
    step=F(1,74309393851613184)
    for a in simplex(len(base),degree):yield tuple(x+step*y for x,y in zip(base,a))
def pivots(M):
    A,r=M.rref()
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(r)]
def minor_adjoint(D,raw,c):
    I=pivots(D.transpose())
    DI=fmpq_mat([[D[i,j] for j in range(D.ncols())] for i in I])
    J=pivots(DI)
    assert len(I)==len(J)
    t=raw[:];t[-1]-=c
    if I:
        P=fmpq_mat([[D[i,j] for j in J] for i in I])
        # y P = t_J. Elements on nonpivot observation rows are exactly zero.
        y=P.transpose().solve(fmpq_mat([[t[j]] for j in J])).transpose()
        assert y*DI==fmpq_mat([t])
    else:
        assert not any(t);y=None
    def read(R,L):
        sub=(y*fmpq_mat([[L[i]] for i in I]))[0,0] if I else 0
        return (R-sub)/c
    for j in range(D.ncols()):assert read(raw[j],[D[i,j] for i in range(D.nrows())])==int(j==D.ncols()-1)
    return read,I,J,y
def demo():
    d,_=verify_detector_support.primary();z=CERT/'order3-centered-separation/order3-centered-separation.zip'
    with ZipFile(z) as f:local=loadzip(f,'local-data.json.gz');cert=loadzip(f,'gram-affine-matrix-cert.json')
    root=Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder/night-rank4'
    with np.load(root/'gram-common-factor-6.npz') as x:cm=x['mat']
    with np.load(root/'gram-affine-ward-6.npz') as x:wm=x['mat']
    M=fmpq_mat(local['parent']);H=fmpq_mat(np.vstack((cm,wm))[[int(i) for i in cert['rows']],:].tolist())
    full=M.tolist()+H.tolist();G=fmpq_mat(local['binary']);a=fmpq_mat([[int(i) for i in d['raw_integer_covector']]])
    ref=fmpq_mat([[x] for x in d['reference_coordinates']]);mix=fmpq_mat([[int(x)] for x in d['mixed_numerators']])/d['mixed_denominator']
    S=(a*mix)[0,0];allraw=a*G;c=(a*(mix-G*ref))[0,0]
    cols=[int(i) for i in cert['cols'][::40]]
    L=fmpq_mat(full);refrow=L*ref
    D=fmpq_mat([[L[i,j] for j in cols]+[refrow[i,0]] for i in range(L.nrows())])
    raw=[allraw[0,j] for j in cols]+[S];f,I,J,y=minor_adjoint(D,raw,c)
    return dict(real_released_subproblem='selected original charged-trace graph directions and actual mixed source; the separate archived transposition covers all 787 columns',
      original_graph_indices=cols,lower_pivots=I,column_pivots=J,adjoint_weights_Q=[str(q) for q in y.entries()],
      exact_column_readings=[str(f(raw[j],[D[i,j] for i in range(D.nrows())])) for j in range(D.ncols())],
      normalization_sha256=sha256(str(c).encode()).hexdigest(),simplex_fixture=list(islice(simplex(3,2),10)))
if __name__=='__main__':print(json.dumps(demo(),indent=2))

