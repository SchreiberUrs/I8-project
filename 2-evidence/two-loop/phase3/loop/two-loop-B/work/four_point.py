"""Exact reconstruction of the pole from the published planar and nonplanar poles."""
from fractions import Fraction as Q
from itertools import permutations

def planar(s,t):
    return Q(2100*s**4-880*s**3*t+215*s*s*t*t+30*s*t**3+12*t**4,196911000)

def nonplanar(s,t,u):
    return Q(40383*s**4-1138*s*s*t*u+144*t*t*u*u,1654052400)

def verify():
    for t in range(7):
        s=1
        u=-s-t
        # BDDPR (4.2), (C.12), (C.15); the common pi/(48 eps (4pi)^11)
        # and (kappa/2)^6 times stu times the stripped tree are omitted.
        double_boxes=sum(a*a*(planar(a,b)+nonplanar(a,b,c)) for a,b,c in permutations((s,t,u)))
        published=438*(s**6+t**6+u**6)-53*(s*t*u)**2
        assert 5791500*double_boxes==published
        assert published==Q(219,2)*(s*s+t*t+u*u)**3+1261*(s*t*u)**2
    # Equality at seven distinct t proves the homogeneous binary sextic identity.
    print("metric K4: 219/2, 1261; stripped K4: 219/32, 1261/16")

if __name__=="__main__":
    verify()
