"""Read the coefficient of the cubic seven-form in a source-sensitive jet.

The geometric coframe is split diagonal. The spinor is the vacuum plus
mask 7. The background has vanishing gravitino value, Weyl tensor and
covariant flux gradient. Keep one odd amplitude multiplying the curl.
"""
from ast import literal_eval
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import json
import numpy as np
import cubic_descent_engine as c
import source_jet
from sixform_cubic_gauge_probe import Zvalue
e = c.e
here = Path(__file__).resolve().parent


def integers(row):
    den = lcm(*(F(x).denominator for x in row.flat))
    scaled = np.array([int(den*x) for x in row.flat], dtype=np.int64).reshape(row.shape)
    return scaled, den


def main():
    data = json.loads((here/'secondary_witness_independent.json').read_text())
    flux = np.zeros(330, dtype=np.int64)
    for ix, x in data['flux'].items():
        flux[e.fours.index(literal_eval(ix))] = x
    curl = np.zeros((11,11,32),dtype=object)
    for key,x in data['rho'].items():
        (a,b),s = literal_eval(key)
        curl[a,b,s],curl[b,a,s] = F(x),-F(x)
    curlvec = np.array([curl[a,b] for a,b in e.pairs]).reshape(-1)
    assert not any(e.T@curlvec)
    delta = e.Q@curlvec
    n = np.zeros(11,dtype=int); m = n.copy()
    n[6], n[7], m[8], m[9] = 1,-1,1,-1
    A = np.outer(n,m*e.eta)-np.outer(m,n*e.eta)
    field = source_jet.flux_array(flux)
    for I,y in zip(e.fours,delta):
        assert y == -sum(A[b,a]*field[I[:j]+(b,)+I[j+1:]]
                         for j,a in enumerate(I) for b in range(11))
    assert not np.any(sum(int(e.eta[b]*A[a,b])*e.gm((a,b))@e.s for a,b in e.pairs))
    R = np.tensordot(flux,e.RF,axes=1)  # 6 times the reduced R02
    L = 4*R@R@R-np.trace(R@R)*R
    grad = np.einsum('ab,kjba,j->k',L,e.DR,flux)
    K = np.array([F(x) for x in data['a_solution_Khat_to_normal_equation']],dtype=object)
    assert np.array_equal(e.JV@K,grad)
    for row in e.nullspace(e.JV,11):
        assert not any(A.T@np.array([row.get(j,0) for j in range(11)],dtype=object))
    # Strip c0^4 / 6^4. At Q_* f = A.f the coframe coefficient
    # changes by -A^t K. The minus from d(E K) reverses this.
    dquartic = A.T@K
    anomaly = np.zeros(11,dtype=object)
    for u in range(11):
        B = np.zeros((11,11),dtype=object)
        for a,b in e.pairs:
            x = e.g1[a]@curl[b,u] - e.g1[b]@curl[a,u] - e.g1[u]@curl[a,b]
            B[a,b],B[b,a] = e.eta[a]*x,-e.eta[b]*x
        # R11 = -c0 E^u B_u, R02 = c0 R/6.
        anomaly[u] = -6*np.trace(L@B)
    assert not np.any(source_jet.flux_square_dual(flux))
    Qr = source_jet.matrices(flux) @ e.s
    assert not np.any(source_jet.gamma_trace(source_jet.matrices(flux)))
    rr,den = integers(curl)
    val = Zvalue(field[None],Qr[None],rr[None])[0].astype(object)
    qz = val/F(17280*den)
    residual = dquartic-anomaly
    scale = next(F(x,y) for x,y in zip(residual,qz) if y)
    assert np.array_equal(residual,scale*qz)
    print('dquartic, anomaly, QZ at index 8:',dquartic[8],anomaly[8],qz[8])
    print('Coefficient of Z, in units c0^4 / 1296:',scale)
    print('Coefficient of Z for unit anomaly:',scale/F(4096*1296))
    assert scale == -54
    assert qz[8] == F(128,9) and residual[8] == -768

if __name__ == '__main__':
    main()
