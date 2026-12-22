"""Local-parameter supersymmetry Ward check on three gravitino component waves.
Uses (2.1)-(2.6) for variations of the cubic and quadratic vertices. For a
nonconstant parameter the quartic Euler operator uses (2.12), whose requisite
Fierz identity (A.13) is independently checked by B3_fierz.py. One Grassmann generator
per spinor slot. Momenta are covectors. Every coefficient is an exact rational.
"""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import prod
from B3_fierz import AX,blade,billabel,eta
from B2_charge_bridge import sign
AX=tuple(AX)
FORMS=tuple(combinations(AX,4))
@lru_cache(None)
def B(s,t,*words):
    """B(s,Gamma^[I] Gamma^[J] ... t) with upper indices."""
    k,v=t,1
    for I in reversed(words):
        M=blade(I)
        if not M:return 0
        k,w=M[k]
        v*=w
    return v*billabel(k) if s==31^k else 0

def evaluate(xi,legs,mom_axis,weights,B=B):
    out=[Q(0) for _ in range(7)]
    pxi=-sum(weights)
    for order in permutations(range(3)):
        x,y,z=order
        mX,sX=legs[x]
        mY,sY=legs[y]
        mZ,sZ=legs[z]
        q=mom_axis
        mult=sign(order)
        # h_m^a = delta e_m^a / i from leg X. All terms have two
        # antisymmetric charge pairings, with the xi generator moved left.
        h=[Q(1,4)*B(xi,sX,(a,)) for a in AX]
        def hl(i,j):
            return eta(j)*h[j] if i==mX else 0
        deriv=(mY,q,mZ)
        det=h[mX]*B(sY,sZ,deriv)
        delta_gamma=0
        for j,idx in enumerate(deriv):
            new=deriv[:j]+(mX,)+deriv[j+1:]
            delta_gamma-=h[idx]*B(sY,sZ,new)
        out[0]+=mult*Q(weights[z],2)*(det+delta_gamma)
        # Vielbein part of the spin connection, linearized using (2.2).
        for n in AX:
            if len({mY,n,mZ})<3:continue
            for a,b in combinations(AX,2):
                dh=((b==q)*(hl(n,a)+hl(a,n))-(a==q)*(hl(n,b)+hl(b,n))
                    +(n==q)*(hl(a,b)-hl(b,a)))
                if dh:
                    out[1]+=mult*Q(weights[x]+pxi,8)*dh*B(sY,sZ,(mY,n,mZ),(a,b))
        # Variation of the Pauli vertex via delta C on X. The oriented two
        # remaining axes are supplied by Gamma_ij in delta C_ij,mX.
        for I in FORMS:
            if q==mX or q not in I or mX not in I:continue
            r=tuple(j for j in I if j not in (q,mX))
            dF=-Q(weights[x]+pxi,4)*sign((q,)+r+(mX,))*eta(r[0])*eta(r[1])*B(xi,sX,r)
            if not dF:continue
            pauli=B(sY,sZ,(mY,)+I+(mZ,))
            if mY!=mZ and mY in I and mZ in I:
                rem=tuple(j for j in I if j not in (mY,mZ))
                pauli+=eta(mY)*eta(mZ)*sign((mY,)+rem+(mZ,))*B(sY,sZ,rem)
            out[2]+=mult*Q(1,8)*dF*pauli
        # Rarita-Schwinger Euler operator on X, varying bar psi through
        # the quadratic supercovariant connection and four-form made from Y,Z.
        if weights[x]==0 and pxi==0:continue
        def high(m,a,b):
            return eta(m)*eta(a)*eta(b)*B(sY,sZ,(a,b,m,mY,mZ))
        def T(m,a,b):
            vector=(int((a,b)==(mY,mZ))-int((b,a)==(mY,mZ)))*eta(m)*B(sY,sZ,(m,))
            return Q(1,8)*(vector-high(m,a,b))
        for m in AX:
            G=(m,q,mX)
            if len(set(G))<3:continue
            for a,b in combinations(AX,2):
                p=B(xi,sX,(a,b),G)
                local=B(xi,sX,(q,m,mX),(a,b)) if pxi else 0
                if p or local:
                    K=(T(m,a,b)-T(a,b,m)-T(b,m,a))/2-Q(1,16)*high(m,a,b)
                    out[3]-=mult*Q(weights[x],2)*K*p
                    out[5]+=mult*Q(pxi,2)*K*local
        if mY==mZ:continue
        for I in FORMS:
            if mY not in I or mZ not in I:continue
            rem=tuple(j for j in I if j not in (mY,mZ))
            # Only the two orderings of the middle pair contribute for these
            # two ordered vector-spinor legs: (3/2)*(2/4!)=1/8.
            hf=Q(1,8)*sign((mY,)+rem+(mZ,))*eta(rem[0])*eta(rem[1])*B(sY,sZ,rem)
            if not hf:continue
            for m in AX:
                G=(m,q,mX)
                if len(set(G))<3:continue
                A=eta(m)*B(xi,sX,I+(m,),G)
                local=eta(m)*B(xi,sX,(q,m,mX),I+(m,)) if pxi else 0
                if m in I:
                    short=tuple(j for j in I if j!=m)
                    A+=2*(-1)**I.index(m)*B(xi,sX,short,G)
                    if pxi:local-=2*(-1)**I.index(m)*B(xi,sX,(q,m,mX),short)
                out[4]-=mult*Q(weights[x],12)*hf*A
                out[6]+=mult*Q(pxi,12)*hf*local
    return tuple(out)

if __name__=="__main__":
    import sys
    xi,q,*data=map(int,sys.argv[1:])
    print(evaluate(xi,list(zip(data[::2],data[1::2])),q,(1,-1,0)))
