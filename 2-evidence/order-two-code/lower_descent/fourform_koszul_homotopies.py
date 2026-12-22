"""Exact finite homotopies for the remaining algebraic four-form lifts.

For each primitive bidegree(p,q)=(2,2),(3,1),(4,0), diagonalize kappa*tau
by exact dominant-weight blocks. Largest block320. Root guesses are
certified by integer annihilators and rational projector traces.
This does not assert that a physical source belongs to im(tau).
"""
from collections import defaultdict
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as F
from math import prod,comb
import numpy as np,json,time
import spencer_general as g
from polynomial_koszul_lift import contract_monomial
root=g.root

def tau_column(key):
    th,ss=key;out=defaultdict(int)
    for i,a in enumerate(th):
        rem=th[:i]+th[i+1:]
        for vv,co in g.VP[a].items():out[rem,tuple(sorted(vv+ss))]+=(-1)**i*co
    return {k:v for k,v in out.items() if v}

def kappa_column(key):
    th,ss=key;out=defaultdict(int)
    for (a,mon),co in contract_monomial(ss):
        if a not in th:
            new=tuple(sorted((a,)+th));sg=(-1)**sum(t<a for t in th)
            out[new,mon]+=sg*co
    return {k:v for k,v in out.items() if v}

def polynomial(roots):
    p=[1]
    for r in roots:
        z=[0]*(len(p)+1)
        for j,v in enumerate(p):z[j]-=r*v;z[j+1]+=v
        p=z
    return p

def run(p,q):
    start=time.time();groups=defaultdict(list)
    for th in combinations(range(11),p):
        for ss in combinations_with_replacement(range(32),q):
            w=tuple(sum(g.VW[a][k] for a in th)+sum(int(g.SW[x,k]) for x in ss) for k in range(5))
            if w==g.dominant(w):groups[w].append((th,ss))
    blocks=[];spectrum=defaultdict(int);total=0
    for w,labs in sorted(groups.items(),reverse=True):
        ix={k:j for j,k in enumerate(labs)};A=np.zeros((len(labs),len(labs)),dtype=np.int64)
        for j,key in enumerate(labs):
            for mid,co in tau_column(key).items():
                for row,b in kappa_column(mid).items():
                    assert row in ix,(w,row)
                    A[ix[row],j]+=co*b
        guesses=np.linalg.eigvals(A.astype(float));assert np.max(np.abs(guesses.imag))<1e-5
        roots=sorted(set(int(round(v.real)) for v in guesses))
        assert all(abs(v.real-round(v.real))<1e-5 for v in guesses)
        M=A.astype(object);identity=np.eye(len(labs),dtype=object);powers=[identity];traces=[len(labs)]
        for k in range(len(roots)):
            powers.append(M@powers[-1]);traces.append(sum(powers[-1][j,j] for j in range(len(labs))))
        pp=polynomial(roots);Z=sum((co*powers[j] for j,co in enumerate(pp)),np.zeros_like(M));assert not np.any(Z)
        ev={}
        for v in roots:
            others=[r for r in roots if r!=v];pp=polynomial(others)
            n=F(sum(co*traces[j] for j,co in enumerate(pp)),prod(v-r for r in others))
            assert n.denominator==1 and n>=0;ev[v]=int(n)
        assert sum(ev.values())==len(labs)
        orb=g.orbit(w)
        for v,n in ev.items():spectrum[v]+=n*orb
        total+=len(labs)*orb
        blocks.append({'weight':w,'orbit':orb,'dimension':len(labs),'spectrum':ev,'exact_annihilator_zero':True})
        print('fourform homotopy',p,q,w,len(labs),ev,time.time()-start,flush=True)
    assert total==comb(11,p)*comb(31+q,q)
    expected={(2,2):166,(3,1):0,(4,0):0}[p,q]
    assert spectrum.get(0,0)==expected
    nz=sorted(v for v in spectrum if v);coeff=[F(1)]
    for v in nz:
        z=[F(0)]*(len(coeff)+1)
        for j,c in enumerate(coeff):z[j]+=c;z[j+1]-=c/v
        coeff=z
    return {'primitive_bidegree':[p,q],'domain_dimension':total,'kernel_tau_dimension':expected,
      'kappa_tau_spectrum':dict(sorted(spectrum.items())),'H_coefficients_ascending':list(map(str,[-v for v in coeff[1:]])),
      'blocks':blocks,'seconds':time.time()-start,
      'formula':'For r in im(tau), primitive=H(kappa*tau) kappa(r); H(x)=(1-product_nonzero_lambda(1-x/lambda))/x.',
      'proof':'The exact diagonalizable operator has ker(kappa*tau) equal in dimension to ker(tau), hence equal. Its inverse on the complementary image gives tau*H(kappa*tau)*kappa(r)=r for every r in im(tau).'}

def main():
    start=time.time();results=[run(p,q) for p,q in [(2,2),(3,1),(4,0)]]
    out={'status':'CERTIFIED_FOURFORM_ALGEBRAIC_HOMOTOPIES','results':results,'seconds':time.time()-start,'scope':__doc__,
      'kernel_dimension_dependencies':'At(2,2), ker(tau) is im(tau from(3,0)) of dimension165 plus the membrane class of dimension1. At(3,1) and(4,0), H_tau^{p>2}=0 and the incoming spaces have negative spinor degree.',
      'limits':'Algebraic right inverses only. They solve a source already in im(tau); they do not establish geometric source compatibility or full I8 consistency.'}
    (root/'fourform_koszul_homotopies.json').write_text(json.dumps(out,indent=2));print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
