"""Project the fibre tensor Phi of a correction column onto the angular-two highest-weight
isotypic part (the space T is built from), split by label nu / exterior degree / middle parity,
and apply B_hi to the part lying in T.  Same-key (contravariant) pairing; modulo P=1009.
"""
import os
import sys, json, itertools, time
import numpy as np
sys.path.insert(0, os.environ.get('N9_BWORK','<private-archive>/n9/bwork')); sys.path.insert(0, os.environ.get('N9_ARCH','<private-archive>/n9/arch/research/work'))
import B5_fourspan_extreme as E
import B5_fourspan_lowering as L
P = E.P
LABELS = [(0,0,0),(2,0,0),(4,0,0),(1,1,0),(3,1,0),(2,2,0),(4,2,0),(3,3,0),(4,4,0),(2,1,1),(4,1,1),(3,2,1),
          (4,3,1),(2,2,2),(4,2,2),(3,3,2),(4,4,2),(4,3,3),(4,4,4)]
TLABELS = {(0,0,0),(1,1,0),(2,2,0),(3,1,0),(4,0,0),(3,2,1),(3,3,0),(4,1,1),(4,2,2),(4,4,0)}

def wt24(m):
    w = [0, 0, 0]
    for i in range(24):
        if (m >> i) & 1:
            h = i // 4
            if h < 3: w[h] += 1
            else: w[h - 3] -= 1
    return tuple(w)

def occ(m):
    return tuple(sum((m >> (4 * h + f)) & 1 for h in range(6)) for f in range(4))

_copies = {}
def copies(nu, n):
    """hw copies of label nu, angular two, exterior degree n; at n=12 tagged by parity"""
    key = (nu, n)
    if key not in _copies:
        if n < 12:
            _copies[key] = [(v, 0) for v in E.basis(n, nu)]
        else:
            _copies[key] = [(v, +1) for v in E.basis(12, nu, even=1)] + [(v, -1) for v in E.basis(12, nu, even=-1)]
    return _copies[key]

def lowered(nu, n, wt):
    """list of (nu, copy index, parity, word index, vector-dict) at weight wt"""
    out = []
    if not L.valid(nu, wt):
        return out
    words = [w for w, _ in L.module(nu, wt)]
    for ci, (v, par) in enumerate(copies(nu, n)):
        for wi, word in enumerate(words):
            x = dict(v)
            for i in word:
                x = L.lower_f(x, i)
            out.append((nu, ci, par, wi, x))
    return out

def solve_mod(G, b):
    n = len(G)
    A_ = np.concatenate((G % P, b.reshape(n, -1) % P), axis=1)
    r = 0; piv = []
    for c in range(n):
        i = next((i for i in range(r, n) if A_[i, c]), None)
        if i is None: continue
        A_[[r, i]] = A_[[i, r]]; A_[r] = A_[r] * pow(int(A_[r, c]), -1, P) % P
        nz = np.flatnonzero(A_[:, c]); nz = nz[nz != r]
        if len(nz): A_[nz] = (A_[nz] - np.outer(A_[nz, c], A_[r])) % P
        piv.append(c); r += 1
    return r, A_[:, n:], piv

def project(Phi, wt, n):
    """returns dict with components; Phi restricted to weight wt, degree n, angular-two flavour weight"""
    k = (n - 4) // 4
    target_occ = (k + 2, k + 2, k, k)
    phi = {m: c for m, c in Phi.items() if m.bit_count() == n and wt24(m) == wt and occ(m) == target_occ}
    vecs = []
    for nu in LABELS:
        vecs += lowered(nu, n, wt)
    if not vecs:
        return dict(phi_terms=len(phi), basis=0, rank=0, comps=[], residual=len(phi))
    keys = sorted(set().union(*[set(x[4]) for x in vecs]) | set(phi))
    ix = {m: i for i, m in enumerate(keys)}
    B = np.zeros((len(vecs), len(keys)), dtype=np.int64)
    for r, x in enumerate(vecs):
        for m, c in x[4].items(): B[r, ix[m]] = c % P
    f = np.zeros(len(keys), dtype=np.int64)
    for m, c in phi.items(): f[ix[m]] = c % P
    G = B @ B.T % P
    rank, sol, piv = solve_mod(G, B @ f % P)
    full = rank == len(vecs)
    alpha = sol[:, 0] if full else None
    res = None; comps = []
    if full:
        proj = alpha @ B % P
        res = int(np.count_nonzero((f - proj) % P))
        for r, x in enumerate(vecs):
            if alpha[r]: comps.append((x[0], x[1], x[2], x[3], int(alpha[r])))
    return dict(phi_terms=len(phi), basis=len(vecs), rank=rank, full=full, residual=res, comps=comps,
                vecs=vecs, alpha=alpha)

def tpart(projs):
    """sum of lowered copy vectors in T (T labels; degree 4,8 all copies; degree 12 even only)"""
    out = {}
    for pr in projs:
        if not pr.get('full'): continue
        for r, x in enumerate(pr['vecs']):
            a = int(pr['alpha'][r])
            if not a: continue
            if x[0] not in TLABELS: continue
            if x[2] == -1: continue
            for m, c in x[4].items(): E.add(out, m, a * c)
    return out
