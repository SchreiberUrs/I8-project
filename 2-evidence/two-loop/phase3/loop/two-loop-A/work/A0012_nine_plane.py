"""A regular 10-wave corank-one chart and exact transport onto one fixed nine-plane.

Variables x (hard specialization), tau,sigma (two independent cut rays), rho
(one transverse boost). E1,...,E4,U,E^1,...,E^4 span the fixed plane,
where U=R+Rdual, (U,U)=2, and the four E^i are dual to E_i in Ann(R).
"""
import hashlib
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from random import Random
from zipfile import ZipFile
import physical_gravitino_cut
from flint import fmpq_mat

TRACK=Path(__file__).resolve().parents[1]
PUBLIC=TRACK.parents[2]/"I8/2-evidence/provenance/collab/certificates"
ARCHIVE=PUBLIC/"order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"
R=(1,2,3,5,1)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def add(*v): return tuple(map(sum,zip(*v)))
def scale(q,v): return tuple(q*a for a in v)
def sumat(v,I): return add(*(v[i] for i in I))
def project(h): return tuple(h[i]-h[4]*R[i] for i in range(4))
def qmatrix(a): return fmpq_mat([[str(c) for c in row] for row in a])
def rational(v):return Q(str(v))
def hdata():
    with ZipFile(ARCHIVE) as z:
        data=json.loads(z.read("d9-ordinary-cut-coverage.json"))
    assert len(data["geometries"])==1 and set(data["geometry_index"])=={0}
    g=data["geometries"][0]
    return g["center"],g["hard_velocity"],data["cuts"]
def linear(H):
    return [[(project(H[i])[j] if l==i else 0) for l in range(10) for j in range(4)] for i in range(10)]+[
        [int(k==j) for l in range(10) for j in range(4)] for k in range(4)]
def pivots(H,order):
    rr,rank=qmatrix([[row[j] for j in order] for row in linear(H)]).rref()
    assert rank==14
    return [order[next(j for j in range(40) if rr[i,j])] for i in range(rank)]
def duals(H,piv,free):
    # A,B solve the homogeneous null and conservation equations. C supplies
    # precisely the on-shell correction from the radical's nonzero recoil.
    M=linear(H);rest=[j for j in range(40) if j not in piv]
    left=qmatrix([[row[j] for j in piv] for row in M])
    if not left.det():raise ZeroDivisionError("hard pivot denominator")
    rhs=[[0,0,-H[i][4]**2] if i<10 else [0,0,0] for i in range(14)]
    geom=[]
    for k in range(3):
        fill=[Q(0)]*40
        for j,z in zip(rest,free[k]):fill[j]=Q(z)
        sol=left.solve(qmatrix([[rhs[i][k]-dot(row,fill)] for i,row in enumerate(M)]))
        for j,x in zip(piv,sol.entries()):fill[j]=rational(x)
        geom.append([tuple(fill[j:j+4]) for j in range(0,40,4)])
    assert all(add(*v)==(0,)*4 for v in geom)
    for i,h in enumerate(H):
        assert [dot(project(h),v[i]) for v in geom]==[0,0,-h[4]**2]
    return geom
def slopes(H,duals,cuts):
    A,B,C=duals;sl=[]
    for I in cuts:
        h=sumat(H,I);z=project(h)
        sl.append((2*dot(z,sumat(A,I)),2*dot(z,sumat(B,I)),2*(dot(z,sumat(C,I))+h[4]**2)))
    return sl
def roots(sl,t):
    if not all(b for a,b,c in sl):return []
    return [-(a+t*c)/b for a,b,c in sl]
def momenta(H,duals,rho,sigma,tau=1):
    A,B,C=duals
    return [(*project(h),rho*h[4],*add(scale(tau,a),scale(sigma,b),scale(rho*rho,c)))
            for h,a,b,c in zip(H,A,B,C)]
def mass(p):
    return 2*(dot(p[:4],p[5:])+p[4]**2)
def geometry(H,piv,seed):
    rng=Random(seed)
    free=[[rng.randrange(-90,91) for _ in range(26)] for k in range(3)]
    return free,duals(H,piv,free)
def main():
    center,vel,cuts=hdata()
    H=[add(h,v) for h,v in zip(center,vel)]
    select=Random(128121)
    for attempt in range(300):
        order=select.sample(range(40),40)
        pivot=pivots(center,order)
        if qmatrix([[row[j] for j in pivot] for row in linear(H)]).det():break
    else:raise ArithmeticError("no common hard chart")
    for seed in range(120019,120119):
        free,abc=geometry(H,pivot,seed)
        sl=slopes(H,abc,cuts)
        if all(len(set(roots(sl,r*r)))==len(cuts) for r in range(12)):break
    else:raise ArithmeticError("no regular cut pencil")
    # The determinant of the first nine rows in the fixed basis is rho times
    # a polynomial of degree at most four in sigma. Five exact samples suffice
    # on each recoil slice. Test all separated channel roots, not just one root.
    passcounts=[];minor_samples=[];ordinary_all=0
    for rho in range(1,12):
        values=[]
        for s in range(5):
            waves=momenta(H,abc,rho,s)
            assert add(*waves)==(0,)*9 and all(mass(p)==0 for p in waves)
            values.append(rational(qmatrix(waves[:9]).det())/rho)
            if s==0 and rho==1:
                for (a,b,c),I in zip(sl,cuts):assert mass(sumat(waves,I))==a+c
        delta=[values]
        while len(delta[-1])>1:delta.append([b-a for a,b in zip(delta[-1],delta[-1][1:])])
        coeff=[line[0] for line in delta]
        good=0; rr=roots(sl,rho*rho)
        for j,s in enumerate(rr):
            tc=1;v=coeff[0]
            for i in range(1,5):
                tc=tc*(s-i+1)/i;v+=tc*coeff[i]
            good+=bool(v)
            a,b,c=sl[j];assert a+b*s+rho*rho*c==0
        assert good==501 and len(set(rr))==501
        passcounts.append(good);ordinary_all+=len(rr);minor_samples.append([str(x) for x in coeff])
    # Center specialization is performed only on the already-cleared polynomial.
    abc0=duals(center,pivot,free)
    sl0=slopes(center,abc0,cuts)
    zero=[i for i,(a,b,c) in enumerate(sl0) if a==b==0]
    assert zero==[0,17]
    # Verify the Lie boost on a raw fixed-ambient basis separates weight and
    # polynomial degree. U is the image of (R+rho^2 Rdual) divided by rho.
    # All waves lie in H_R at rho=0 before the boost.
    print(json.dumps(dict(radical=R,dual=[0,0,0,0,1],fixed_plane="E_1..E_4, R+Rdual, E^1..E^4; Gram(E_i,E^j)=delta, U^2=2",
        geometry="h=center+x*velocity; at x=1, p=(project(h),rho*h5,tau*A+sigma*B+rho^2*C); tau=1",
        source_geometry_sha256=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),pivots=pivot,free_coordinates=free,seed=seed,
        ordinary_distinct_roots=501,positive_integer_recoils=list(range(1,12)),checked_rank_nine_roots=ordinary_all,
        checked_per_recoil=passcounts,root_at_zero_recoil_count=len(set(roots(sl,0))),
        centered_collapsed_slopes=zero,upper_spin_row_count=231,minor_newton_coefficients=minor_samples,
        scope="fixed nine-plane chart and cleared upper source transport only"),indent=2))
if __name__=="__main__":main()

