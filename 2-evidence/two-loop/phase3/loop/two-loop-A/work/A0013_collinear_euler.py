"""Closed plane field-redefinition adjustments on the D0 one-direction tests.
Verify every Bose momentum shape through degree twenty and generate explicit
nonzero simple poles using only strength-dependent field redefinitions.
"""
from itertools import product
from math import factorial,comb,prod
from fractions import Fraction as Q
from hashlib import sha256
from time import perf_counter
import json
from A0013_angular_transfer import controls
from A0013_fp_double_path import weights

def partitions(m,n,top=None):
    if n==0:
        if m==0:yield ()
        return
    for d in range(0,min(m,top if top is not None else m)+1):
        if d*(n-1)<m-d:continue
        for q in partitions(m-d,n-1,d):yield (d,)+q

def conserved_monomials(n,d):
    tab=[1]+[0]*d
    for i in range(2,n+1):
        for j in range(i,d+1):tab[j]+=tab[j-i]
    return tab[d]

def boost(j):return Q(-comb(2*j,j-1),4**j) if j else Q()

def main():
    controls();st=perf_counter();rows=[];digest=sha256();mixed=[]
    for n in (4,6,8,10):
        ws=weights(n);w2=18-n;k=w2//2
        # Contract E(C_i) and div Box^k F_j, pair all remaining strengths.
        # The constant conventions are E=+w_i^2 C_i and unit normalized forms.
        val=sum(ws[i]**2*ws[j]**(2+2*k)*prod(ws[l] for l in range(n) if l not in (i,j))
                for i,j in product(range(n),repeat=2) if i!=j)*factorial(n-2)
        assert val==-factorial(n-2)*prod(ws)*sum(w**(2+2*k) for w in ws) and val
        basis=list(partitions(20,n));tested=0
        for d in basis:
            i=next(j for j,v in enumerate(d) if v>=2)
            rem=list(d);rem[i]-=2
            atoms=[j for j,c in enumerate(rem) for _ in range(c)]
            pairs=list(zip(atoms[::2],atoms[1::2]));assert len(pairs)==9
            target=prod(x**p for x,p in zip(ws,d))
            recovered=ws[i]**2*prod(ws[u]*ws[v] for u,v in pairs)
            assert target==recovered;tested+=1
            digest.update(repr((d,i,pairs)).encode())
        stride=n//2
        # Verify the chosen boost extraction by direct Laurent expansion.
        la={0:Q(1)};ex=[]
        for j in range(1,stride+1):
            nxt={}
            for a,v in la.items():
                for b,c in ((-2,Q(-1,4)),(0,Q(1,2)),(2,Q(-1,4))):nxt[a+b]=nxt.get(a+b,0)+v*c
            la=nxt;assert la[-2]==boost(j)
            ex.append(str(val*la[-2]))
        rows.append(dict(n=n,unconserved_shapes=tested,conserved_symmetric_momentum_shapes=conserved_monomials(n,20),
            positive_even_spins=stride,strict_strength_reference=str(val),simple_poles_by_normal_pair_count=ex))
    for n in range(2,11):
        for s in range(0,n+1,2):
            if n==10 and s:continue
            d=20-s//2;unpaired=s//2+1
            assert d-unpaired>n
            mixed.append([n,s,d,unpaired,d-unpaired])
    return dict(pure_forms=rows,mixed_derivative_bounds=mixed,word_encoding_sha256=digest.hexdigest(),seconds=perf_counter()-st)
if __name__=='__main__':print(json.dumps(main(),indent=2))
