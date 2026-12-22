"""Exact Clifford check of GSS Q_ca, with completely unrestricted rho_uv.
No GammaExtract, gamma-trace assumption, matrix rounding or spinor sampling.
Complexification permits an orthonormal Euclidean frame; coefficients rational.
"""
from itertools import combinations
from collections import defaultdict
from fractions import Fraction as F
import json
from pathlib import Path

D=11
def blade(seq):
    if len(set(seq))!=len(seq): return 0,0
    return sum(1<<x for x in seq), (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
def prod(*seqs):
    m,s=0,1
    for seq in seqs:
        b,t=blade(seq); s*=t
        s*=(-1)**sum((b&((1<<i)-1)).bit_count() for i in range(D) if m>>i&1)
        m^=b
    return m,s
def add(out,coef,seqs,rho):
    r,t=blade(rho)
    if not t:return
    m,s=prod(*seqs)
    out[(r,m)]+=coef*t*s
def q(c,a):
    out=defaultdict(F)
    add(out,F(32),[],[c,a])
    for bs in combinations([x for x in range(D) if x!=a],3):
        all4=(a,)+bs
        for ij in combinations(range(4),2):
            kl=tuple(k for k in range(4) if k not in ij)
            sign=(-1)**sum(i>k for i in ij for k in kl)
            add(out,-F(1,3)*sign,[bs,[c],[all4[i] for i in ij]],[all4[k] for k in kl])
    for bs in combinations([x for x in range(D) if x!=a],4):
        for ij in combinations(range(4),2):
            kl=tuple(k for k in range(4) if k not in ij)
            sign=(-1)**sum(i>k for i in ij for k in kl)
            add(out,F(1,6)*sign,[(a,)+bs,[c],[bs[i] for i in ij]],[bs[k] for k in kl])
    for b,d in combinations(range(D),2):
        add(out,-F(1,2),[[b,d],[c],[b]],[d,a])
        add(out,F(1,2),[[b,d],[c],[a]],[b,d])
        add(out,-F(1,2),[[b,d],[c],[d]],[a,b])
    return {k:v for k,v in out.items() if v}
def left_gamma(out,j):
    new=defaultdict(F)
    for (r,m),v in out.items():
        s=(-1)**((m&((1<<j)-1)).bit_count())
        new[(r,m^(1<<j))]+=s*v
    return new
def basis(a):
    u,v=defaultdict(F),defaultdict(F)
    for b in range(D): add(u,F(1),[[b]],[a,b])
    for b,d in combinations(range(D),2): add(v,F(2),[[a,b,d]],[b,d])
    return u,v
def fit(x,a):
    u,v=basis(a)
    # rank-one versus rank-three Clifford basis are disjoint.
    alpha=next(x[k]/z for k,z in u.items() if z)
    beta=next(x[k]/z for k,z in v.items() if z)
    assert all(x.get(k,0)==alpha*u.get(k,0)+beta*v.get(k,0) for k in x.keys()|u.keys()|v.keys())
    return [str(alpha),str(beta)]
results=[]
for free in range(D):
    l,r=defaultdict(F),defaultdict(F)
    for j in range(D):
        for k,v in left_gamma(q(j,free),j).items(): l[k]+=v
        for k,v in left_gamma(q(free,j),j).items(): r[k]+=v
    results.append({'free_index':free,'Gamma_c_times_32Q_ca':fit(l,free),'Gamma_a_times_32Q_ca':fit(r,free)})
report={'basis':['Gamma^b rho_ab','Gamma_a{}^{bc} rho_bc'], 'results':results,
        'assumptions':'rho is antisymmetric only; no gamma-trace constraint',
        'status':'PASS: exact full operator equality for all eleven free indices'}
dest=Path(__file__).with_name('q-unrestricted.json')
dest.write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
