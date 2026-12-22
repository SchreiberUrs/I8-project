"""Exact small-weight construction of a harmonic projector on Sym^4 S.

Let V(f)=sum_a v^a f_a and K(r)_a=kappa_a r, where f has spinor
degree2. The smaller KV operator has dimension5808, versus52360 for
VK on scalar quartics. Its nonzero spectrum gives a short polynomial
projector onto the pure-spinor quotient. All weight blocks are exact.
"""
from collections import defaultdict
from itertools import combinations_with_replacement
from fractions import Fraction as F
import numpy as np,json,time
import spencer_general as g
import secondary_exact as e
root=g.root

def setup():
    P=np.zeros((11,11),dtype=np.int64)
    for j in range(5):P[2*j,2*j]=P[2*j,2*j+1]=P[2*j+1,2*j]=1;P[2*j+1,2*j+1]=-1
    P[10,10]=1;Pi2=P.T.copy();Pi2[10,10]=2
    ci=-e.CC;assert np.array_equal(ci@e.CC,np.eye(32,dtype=int))
    raw=np.array([int(e.eta[a])*e.G[a]@ci for a in range(11)])
    K2=np.einsum('ab,bij->aij',Pi2.T,raw,optimize=True)
    return K2

def main():
    start=time.time();K=setup();groups=defaultdict(list)
    for a in range(11):
        for ss in combinations_with_replacement(range(32),2):
            w=tuple(g.VW[a][k]+int(g.SW[ss[0],k]+g.SW[ss[1],k]) for k in range(5))
            if w==g.dominant(w):groups[w].append((a,ss))
    cache={}
    def contract(mon):
        if mon not in cache:
            v=defaultdict(int)
            for i in range(4):
                for j in range(i+1,4):
                    rem=tuple(mon[k] for k in range(4) if k not in [i,j])
                    for a in np.flatnonzero(K[:,mon[i],mon[j]]):v[int(a),rem]+=2*int(K[a,mon[i],mon[j]])
            cache[mon]=dict(v)
        return cache[mon]
    blocks=[];spectrum=defaultdict(int);total=0
    for w,labs in sorted(groups.items(),reverse=True):
        ix={k:j for j,k in enumerate(labs)};A=np.zeros((len(labs),len(labs)),dtype=np.int64)
        for j,(c,ss) in enumerate(labs):
            for vv,co in g.VP[c].items():
                for row,a in contract(tuple(sorted(vv+ss))).items():
                    assert row in ix,(w,row)
                    A[ix[row],j]+=co*a
        # Floating eigenvalues are only candidate integer roots. All conclusions
        # below are verified by arbitrary-precision integer polynomial identities
        # and rational ranks; no numerical rank/eigenvalue threshold is evidence.
        guesses=np.linalg.eigvals(A.astype(float));assert np.max(np.abs(guesses.imag))<1e-6
        roots=sorted(set(int(round(v.real)) for v in guesses))
        assert all(abs(v.real-round(v.real))<1e-6 for v in guesses)
        M=A.astype(object);identity=np.eye(len(labs),dtype=object);Z=identity.copy();ev={}
        for v in roots:
            Z=(M-v*identity)@Z
            ev[v]=len(labs)-len(e.basis_rows(M-v*identity))
        assert not np.any(Z) and sum(ev.values())==len(labs)
        orb=g.orbit(w)
        for v,n in ev.items():spectrum[int(v)]+=int(n)*orb
        total+=len(labs)*orb
        blocks.append({'weight':w,'orbit':orb,'dimension':len(labs),'twice_KV_spectrum':{str(v):int(n) for v,n in ev.items()},'distinct_root_polynomial_zero_exact':True})
        print('harmonic block',w,len(labs),dict(ev),time.time()-start,flush=True)
    assert total==5808 and spectrum[0]==66
    nonzero=sorted(F(v,2) for v in spectrum if v);p=[F(1)]
    for lam in nonzero:
        z=[F(0)]*(len(p)+1)
        for j,v in enumerate(p):z[j]+=v;z[j+1]-=v/lam
        p=z
    report={'status':'CERTIFIED_QUARTIC_SPINOR_HARMONIC_PROJECTOR','KV_domain_dimension':total,'KV_kernel_dimension':spectrum[0],
      'ideal_rank':total-spectrum[0],'quotient_dimension':52360-total+spectrum[0],
      'KV_eigenvalues':{str(F(v,2)):n for v,n in sorted(spectrum.items())},
      'projector_polynomial_ascending':list(map(str,p)),'blocks':blocks,'seconds':time.time()-start,
      'formula':'P_A=P(VK), P(x)=product_nonzero_eigenvalues(1-x/lambda); V=sum v^a multiplication, K=(Gamma_a C^-1)partial_s^2.',
      'proof':'KV is diagonalizable on every exact weight block, with kernel equal in dimension to ker V. Thus VK is invertible on im V and P(VK) projects to ker K along im V. Dimensions agree with the pure-spinor quartic quotient.',
      'scope':__doc__}
    (root/'spinor_quartic_harmonic_projector.json').write_text(json.dumps(report,indent=2));print({k:v for k,v in report.items() if k!='blocks'},flush=True)
if __name__=='__main__':main()
