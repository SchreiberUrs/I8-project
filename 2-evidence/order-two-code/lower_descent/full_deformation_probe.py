"""Exploratory lower-field-order cycles at the secondary witness.
Uses exact rational classical spinorial derivative of rho, including F^2.
"""
import secondary_exact as e
import numpy as np
from fractions import Fraction as Fr
from itertools import product,permutations
import json,ast
from pathlib import Path

data=json.loads(Path(__file__).with_name('secondary_witness_independent.json').read_text())
flux={ast.literal_eval(k):int(v) for k,v in data['flux'].items()}
F=np.zeros((11,)*4,dtype=np.int64)
for I,z in flux.items():
    for seq in permutations(I):F[seq]=e.sign(seq)*z
rho=np.zeros((11,11,32),dtype=object)
for key,val in data['rho'].items():
    (a,b),j=ast.literal_eval(key);rho[a,b,j]=Fr(val);rho[b,a,j]=-Fr(val)
H12=np.zeros((11,32,32),dtype=np.int64)
for a in range(11):
    for I,z in flux.items():
        if a in I:
            rem=tuple(x for x in I if x!=a)
            H12[a]+=2*z*e.sign((a,)+rem)*int(np.prod(e.eta[list(rem)]))*e.gm(rem)
        else:H12[a]-=z*int(np.prod(e.eta[list(I)]))*e.gm((a,)+I)
T=np.zeros((11,11),dtype=np.int64)
for a,b in product(range(11),repeat=2):
    T[a,b]=sum(int(e.eta[c]*e.eta[d]*e.eta[f])*int(F[a,c,d,f])*int(F[b,c,d,f]) for c,d,f in product(range(11),repeat=3))
F2=sum(int(e.eta[a])*int(T[a,a]) for a in range(11))
Ricci=np.array([[Fr(int(T[a,b]),12)-(Fr(F2*int(e.eta[a]),144) if a==b else 0) for b in range(11)] for a in range(11)],dtype=object)
scalar=sum(int(e.eta[a])*Ricci[a,a] for a in range(11))
S=np.array([[(Ricci[a,b]-(scalar*int(e.eta[a])/20 if a==b else 0))/9 for b in range(11)] for a in range(11)],dtype=object)
R=np.zeros((11,)*4,dtype=object)
for a,b,c,d in product(range(11),repeat=4):
    R[a,b,c,d]=(int(e.eta[a])*S[b,d] if a==c else 0)-(int(e.eta[a])*S[b,c] if a==d else 0)-(int(e.eta[b])*S[a,d] if b==c else 0)+(int(e.eta[b])*S[a,c] if b==d else 0)
assert all(sum(int(e.eta[b])*R[a,b,c,b] for b in range(11))==Ricci[a,c] for a,c in product(range(11),repeat=2))
Dr=np.zeros((11,11,32),dtype=object)
matrices=np.zeros((11,11,32,32),dtype=object)
for a,b in e.pairs:
    M=(H12[a]@H12[b]-H12[b]@H12[a]).astype(object)/Fr(144)
    for c,d in e.pairs:
        if R[a,b,c,d]:M+=R[a,b,c,d]*int(e.eta[c]*e.eta[d])*e.gm((c,d))/Fr(2)
    matrices[a,b]=M;matrices[b,a]=-M;Dr[a,b]=M@e.s;Dr[b,a]=-Dr[a,b]
trace=np.array([sum((int(e.eta[b])*e.G[b]@matrices[a,b] for b in range(11)),np.zeros((32,32),dtype=object)) for a in range(11)])
print('F2',F2,'scalar',scalar,'gamma trace D rho nonzero entries',np.count_nonzero(trace),flush=True)
assert not np.any(trace)
U=np.array([[e.bi((a,b)) for b in range(11)] for a in range(11)])
Uup=U*e.eta[:,None]*e.eta[None,:]
r0=np.einsum('j,abj->ab',e.s@e.CC,rho)
d0=np.einsum('j,abj->ab',e.s@e.CC,Dr)
r1=np.array([np.einsum('j,abj->ab',e.s@e.CC@e.G[c],rho) for c in range(11)])
d1=np.array([np.einsum('j,abj->ab',e.s@e.CC@e.G[c],Dr) for c in range(11)])
def cycle_map(derivative):
    d0=np.einsum('j,abj->ab',e.s@e.CC,derivative)
    d1=np.array([np.einsum('j,abj->ab',e.s@e.CC@e.G[c],derivative) for c in range(11)])
    Ymap=np.zeros((11,1760),dtype=object)
    for c,d in zip(*np.nonzero(Uup)):
        for b,f,g,h in zip(*np.nonzero(F)):
            fac=int(Uup[c,d]*F[b,f,g,h]*e.eta[b]*e.eta[f]*e.eta[g]*e.eta[h])
            e.putrho(Ymap[b],int(d),int(h),e.s@e.CC,fac*d1[f,c,g])
            e.putrho(Ymap[b],int(c),int(g),e.s@e.CC@e.G[f],-fac*d0[d,h])
    return U@Ymap
Zmap=cycle_map(Dr)
rvec=np.concatenate([rho[a,b] for a,b in e.pairs])
out=Zmap@rvec
print('d cycle U_ab U^cd F^befg (s Gamma_e rho_cf)(s rho_dg):',list(map(str,out)),flush=True)
combined=e.basis_rows(np.vstack((e.T,e.Q)))
bad=[(a,len(e.reduce(e.spfrac(row),combined)[0])) for a,row in enumerate(Zmap) if e.reduce(e.spfrac(row),combined)[0]]
print('rows not factoring through Q modulo trace:',bad,flush=True)

def weyl_derivative(i,j,k,l):
    # Sectional curvature with vanishing Ricci, exact at every spinor.
    D=np.zeros((11,11,32),dtype=object)
    for a,b,co in [(i,j,1),(k,l,1),(i,k,-1),(j,l,-1)]:
        # R_abab = eta_a eta_b co; the spin connection is R Gamma/2.
        D[a,b]=Fr(co,2)*e.gm((a,b))@e.s;D[b,a]=-D[a,b]
    assert all(not np.any(sum((int(e.eta[b])*e.G[b]@D[a,b] for b in range(11)),np.zeros(32,dtype=object))) for a in range(11))
    return D
for inds in [(0,1,2,3),(4,5,6,7),(6,7,8,9),(4,6,8,10),(5,6,8,9)]:
    zout=cycle_map(weyl_derivative(*inds))@rvec
    print('Weyl variation',inds, list(map(str,zout)),flush=True)
