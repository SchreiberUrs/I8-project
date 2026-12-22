#!/usr/bin/env python3
"""G4b audit: generic check of B10's '153 of 2,916' protected-span count (NOTE-B-0010-17).
Eight neutral legs with hard directions h_i in K=F^4: h1=h2, h3=h4 (two repeated directions), h5..h8 simple.
Leg polarization space K/<h_i> (dim 3). Protected tuples: T(q)=(x)_i [q]_i for a common q in K, plus, at a repeated
direction h, independent polarizations on its two legs (q=h). Compute the linear span mod p, ordered (3^8=6561) and
after Bose symmetrization of the two repeated pairs (6*6*81=2916). Random generic hard directions (not B10's
actual momenta)."""
import random, sys, itertools
import numpy as np
import flint
P=1000003
rng=random.Random(int(sys.argv[1]) if len(sys.argv)>1 else 7)
h=[[rng.randrange(P) for _ in range(4)] for _ in range(6)]
H=[h[0],h[0],h[1],h[1],h[2],h[3],h[4],h[5]]
# quotient map K -> K/<h>: choose 3 linear functionals vanishing on h (basis of annihilator)
def annihilator(v):
    M=flint.nmod_mat([[x] for x in v],P)   # 4x1
    # find basis of {w : w.v=0}: solve via nullspace of 1x4 row
    R=flint.nmod_mat([v],P)
    X,nul=R.nullspace()
    cols=[[int(X[i,j]) for i in range(4)] for j in range(nul)]
    return cols  # 3 vectors w with w.v=0 -> functionals
Ann=[annihilator(v) for v in H]
def quot(i,q):  # coordinates of [q]_i
    return [sum(w[k]*q[k] for k in range(4))%P for w in Ann[i]]
def tens(vecs):
    out=np.array([1],dtype=object)
    for v in vecs:
        out=np.outer(out,np.array(v,dtype=object)).reshape(-1)%P
    return [int(x) for x in out]
def sym_pairs(t):
    # t ordered 3^8 tensor; symmetrize in (0,1) and (2,3) and project to Sym^2 x Sym^2 x 3^4 coordinates
    T=np.array(t,dtype=object).reshape([3]*8)
    T=(T+T.transpose(1,0,2,3,4,5,6,7))%P
    T=(T+T.transpose(0,1,3,2,4,5,6,7))%P
    idx2=[(a,b) for a in range(3) for b in range(a,3)]
    out=[]
    for (a,b) in idx2:
        for (c,d) in idx2:
            for rest in itertools.product(range(3),repeat=4):
                out.append(int(T[(a,b,c,d)+rest]))
    return out
gen=[]
for _ in range(200):
    q=[rng.randrange(P) for _ in range(4)]
    gen.append(tens([quot(i,q) for i in range(8)]))
extra=[]
for rep in (0,2):   # repeated direction legs (0,1) or (2,3)
    q=H[rep]
    for _ in range(6):
        a=[rng.randrange(P) for _ in range(3)]; b=[rng.randrange(P) for _ in range(3)]
        vecs=[quot(i,q) for i in range(8)]
        vecs[rep]=a; vecs[rep+1]=b
        extra.append(tens(vecs))
def rank(rows):
    return flint.nmod_mat(rows,P).rank()
r_gen=rank(gen)
r_all=rank(gen+extra)
r_sym=rank([sym_pairs(t) for t in gen+extra])
print("ordered span of generic T(q):", r_gen, "(B10: 153)")
print("ordered span incl. independent polarizations at repeated directions:", r_all, "(B10: 159 of 6561)")
print("Bose-symmetrized span:", r_sym, "(B10: 153 of 2916)")
