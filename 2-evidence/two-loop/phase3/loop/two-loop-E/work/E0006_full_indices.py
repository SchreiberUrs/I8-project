"""Literal full-index (2.30) audit and a real-Lorentzian on-shell momentum."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
import numpy as np
from E0006_b_audit import AX,SP,C,GG,E,S,alternator,blade,fixture,form,make,physical_threeform,rvec,sparse,word

def full_coefficients(l,b,r,p):
    # Keep all 11^3 momentum-triple entries, including identically canceled
    # repeated indices. The integer bounds below certify both int64 einsums.
    Bd=np.zeros((11,11),dtype=np.int64); Pd=Bd.copy();Mu=Bd.copy()
    for a,bx in product(AX,repeat=2):
        A=form((a,bx))
        Bd[a,bx]=S[a]*S[bx]*int(b@C@A@b)
        Pd[a,bx]=S[a]*S[bx]*int(b@C@A@r)
        Mu[a,bx]=int(l@C@A@l)
    L2=Bd[:,:,None,None]*Pd[None,None,:,:]-Pd[:,:,None,None]*Bd[None,None,:,:]
    five=np.zeros((11,)*5,dtype=np.int64)
    for tup in combinations(AX,5):
        val=int(l@C@blade(tup)@l)
        if not val: continue
        for ix in permutations(tup):
            inversions=sum(a>c for t,a in enumerate(ix) for c in ix[t+1:])
            five[ix]=(-1)**inversions*val
    maxl=int(np.max(np.abs(L2)));maxf=int(np.max(np.abs(five)))
    assert 2*int(np.max(np.abs(Bd)))*int(np.max(np.abs(Pd)))<2**60
    bound=9*11**3*maxl*maxf
    assert bound<2**60
    H=(7*np.einsum('abck,abcij,k->ijk',L2,five,np.array(S),optimize=True)
       +2*np.einsum('abcb,acijk,b->ijk',L2,five,np.array(S),optimize=True))
    eta=int((Bd*Mu).sum())
    D=np.zeros((32,32),dtype=object);N=np.zeros(32,dtype=object)
    sign_perms=[(perm,alternator(perm)[0]) for perm in permutations(range(3))]
    slots=0
    for i,j,k in product(AX,repeat=3):
        t=(i,j,k);h=int(H[t])
        if not h: continue
        slots+=1
        D+=h*S[i]*S[j]*S[k]*rvec(form(t)@C)
        six=np.zeros(32,dtype=object)
        for (a,bx,c),sg in sign_perms:
            m,n=t[a],t[bx]
            six+=sg*S[m]*S[n]*p[t[c]]*(form((m,n))@l)
        N+=h*six
    return D*F(-1,12*14*eta**2),N*F(2,6*14*eta**2),slots,bound

def run():
    l,b,r,off=fixture()
    # Choose a real (2+1)-dimensional Lorentz subspace. The other four
    # negative Clifford axes can be Wick rotated at fixed real momentum.
    null=rvec([3,0,0,0,0,5,4,0,0,0,0])
    results=[]
    for p in (off,null):
        A,u,slots,bound=full_coefficients(l,b,r,p)
        z=make(l,b,r,p,'CK')
        assert not (A-z['A']).any() and not (u-z['u']).any()
        got=[]
        for j in SP:
            wave=({1<<j:1},{},{},{})
            first=word(z,'bb',0,wave)
            assert not first[0] and first[1].get(0,0)==z['W'][j]
            got.append(first[1].get(0,0))
        results.append(dict(box=str(z['norm']),ordered_tensor_entries=slots,
                            rank_three_int64_bound=bound,all_32_nested_theta_probes=sparse(got)))
    z=make(l,b,r,null,'Karlsson')
    karl=physical_threeform(z);ck=physical_threeform(make(l,b,r,null,'CK'))
    assert ck==karl and ck['b_square']=='-75/32'
    return dict(full_literal_CK=results,real_null_axes=[0,5,6],covector=list(map(int,null)),
                physical_threeform_both_printed_operators=ck)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
