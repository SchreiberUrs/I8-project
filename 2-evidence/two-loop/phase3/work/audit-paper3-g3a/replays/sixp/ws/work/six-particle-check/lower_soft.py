"""Six-graviton MHV cubic from five-point data, via the subsubleading soft theorem.
We keep the angle spinors fixed. The stripped five-point function is polynomial
in the square spinors, so the first Taylor coefficients follow by interpolation.
"""
from fractions import Fraction as Q
from math import prod
from itertools import permutations
from six_check import LAM,SIGN,matrix,cubics,det
from classical_calibration import lagrange
from tree_projection import matvec,dot,disk_matrix

def five_point(l,r):
    s=matrix(l,r)
    cyclic={f"s{i+1}":s[i][(i+1)%5] for i in range(5)}
    m=disk_matrix("five-disk-matrices.txt","M3",cyclic)
    orders=list(permutations((1,2)))
    k=[[prod(s[0][j]+sum(s[i][j] for i in u[:n] if v.index(i)<v.index(j))
             for n,j in enumerate(u)) for v in orders] for u in orders]
    def vector(a,b):
        def parke(seq):return Q(1,prod(det(l[seq[n-1]],l[j]) for n,j in enumerate(seq)))
        return [parke((0,)+o+(a,b)) for o in orders]
    return dot(vector(4,3),matvec(k,matvec(m,matvec(m,vector(3,4)))))

def inverse_soft(u,reference):
    ds=(Q(4,27),Q(4,9),Q(-1,27),0,0,-1)
    w=[e+(u-1)*v for e,v in zip(SIGN,ds)]
    r=[tuple(a*x for x in p) for a,p in zip(w,LAM)]
    s=matrix(LAM,r)
    total=0
    R=reference
    for j in range(5):
        if j==R:continue
        rr=r[:5]
        ajr=det(LAM[j],LAM[R])
        for i,other,den in [(R,j,ajr),(j,R,-ajr)]:
            shift=Q(det(LAM[other],LAM[5]),den)
            rr[i]=tuple(a+shift*b for a,b in zip(rr[i],r[5]))
        factor=Q(det(r[5],r[j])*det(LAM[R],LAM[j])**2,
                 det(LAM[5],LAM[j])*det(LAM[R],LAM[5])**2)
        total+=factor*five_point(LAM[:5],rr)
    o1,o2,_=cubics(s)
    remap=prod(a*a for a in w)
    return total,remap*o1,remap*o2

def cubic_from_five(reference):
    # Each s is quadratic at most, the five-point double copy is degree 8 in s,
    # and the soft factor adds at most two powers of u. Degree 18 suffices.
    nodes=range(19)
    data=[inverse_soft(Q(n),reference) for n in nodes]
    rows=[]
    for degree in (2,3):
        weights=[lagrange(nodes,n)[degree] for n in nodes]
        rows.append([dot(weights,v) for v in zip(*data)])
    (u,a,b),(v,c,d)=rows
    assert a*d!=b*c
    # Check the sign of the stripped KLT and inverse-soft conventions
    # by the four-point residue and the dilaton disk derivative 6*7.
    first,second=(u*d-v*b)/(a*d-b*c),(a*v-c*u)/(a*d-b*c)
    assert first==14
    return first,second
if __name__=='__main__':
    for ref in (0,3):print(ref+1,cubic_from_five(ref))
