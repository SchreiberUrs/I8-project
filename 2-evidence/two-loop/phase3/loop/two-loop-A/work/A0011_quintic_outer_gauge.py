"""Remove individual lift dependence of both complete six-wave outer-sector simple-pole returns.
Work with a repeated residual row; polarization recovers the four independent flavours."""
from A0011_quintic_potential import Q,np,J,O,T,S,N,Random,controls,W,digest,det4,pf,mix,momenta,potentials,ED
from A0011_six_normal import inv,vector,E
from A0011_quintic_cut import canon
from flint import fmpq_mpoly_ctx,fmpq
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path
import json
C=fmpq_mpoly_ctx.get(('t','e'));t,e=C.gens()
def fq(z):return fmpq(str(z))
def rat(z):return Q(str(z))
B=[]
for i,j in ((0,1),(0,2),(0,3),(1,2),(1,3)):
    A=np.zeros((4,4),object);A[i,j]=1;A[j,i]=-1
    if (i,j)==(0,1):A[2,3]=-1;A[3,2]=1
    B.append(A)
BI=inv(np.array([[mix(a,b) for b in B] for a in B],object))
def bil(a,b):return mix(a,b)
def Vof(p,w):
    h=np.array([w@p@O@b@w for b in B],object)
    return sum((c*b for c,b in zip(BI@h,B)),np.zeros((4,4),object))
def seed(M):
    # A symmetric off-conservation extension; diagonal entries use the bilinear form.
    es=list(combinations(range(5),2));s2=sum(M[a,b]**2 for a,b in es)
    gram=sum(det4(np.delete(np.delete(M,i,axis=0),i,axis=1)) for i in range(5))/5
    z=0
    for a,b in es:
        x,y,v=[k for k in range(5) if k not in (a,b)]
        z+=M[a,b]**3*M[x,y]*M[y,v]*M[v,x]
    return [2*gram*s2,2*z/3]
def coeff(p,i,j,V):
    rem=[k for k in range(6) if k!=i];jj=rem.index(j)
    M=np.array([[C.constant(-fq(bil(p[a],p[b]))) for b in rem] for a in rem],object)
    for k,a in enumerate(rem):
        if a==j:continue
        d=-t*fq(bil(p[i],p[a]))-e*fq(bil(V,p[a]));M[k,jj]+=d;M[jj,k]=M[k,jj]
    M[jj,jj]-=2*t*fq(bil(p[i],p[j]))+2*e*fq(bil(V,p[j]))+2*t*e*fq(bil(p[i],V))+e**2*fq(bil(V,V))
    # fmpq_mpoly uses exact quotient by integer constants.
    return [{k:rat(v) for k,v in h.terms()} for h in seed(M)]
def sumrow(P,ws,with_contact):
    p=momenta(P);assert all(not pf(q) for q in p) and not np.any(sum(p))
    k=[q@w for q,w in zip(p,ws)];assert not np.any(sum(k))
    V=[Vof(q,w) for q,w in zip(p,ws)]
    assert all(not bil(a,b) for a,b in zip(p,V))
    path={(i,j):coeff(p,i,j,V[i]) for i in range(6) for j in range(6) if i!=j}
    out=[Q(0),Q(0)]
    for i,j in ED:
        s=bil(p[i],p[j]);assert s
        a,b=bil(V[i],p[j]),bil(V[j],p[i]);kk=k[i]@O@k[j];mixed=bil(V[i],V[j])
        for h in range(2):
            u,v=path[i,j][h],path[j,i][h]
            v0=sum(c for (n,q),c in u.items() if not q);assert v0==sum(c for (n,q),c in v.items() if not q)
            out[h]+=v0*((a-b+2*kk)**2/s+(2*mixed if with_contact else 0))
            if not with_contact:continue
            for g,x,sign in ((u,a,1),(v,b,-1)):
                out[h]-=x*g.get((0,1),0)
                for n in range(2,5):
                    out[h]-=Q(2,n)*x*g.get((n-1,1),0)-Q(2,n*(n-1))*s*g.get((n-2,2),0)
                out[h]-=4*sign*kk*sum(Q(1,n)*g.get((n-1,1),0) for n in range(1,5))
    return out
def tests(seed0=137):
    # Generic nonplanar six-wave frame from the archive, all pair invariants nonzero.
    from A0011_quintic_covariant import T
    from A0011_normal_sewing import M
    P=M.S.frame(428)[:4];rng=Random(seed0);ker=S.P.kernel(P@T.little(6))
    r=np.array([rng.randint(-3,3) for _ in ker],object)@ker
    aa=[potentials(P,[[r]],u)[0][0] for u in (17,31)]
    v=np.array(list(map(Q,(2,-3,4,1))),object)
    vals=[sumrow(P,q,True) for q in [aa[0],aa[1],[w+v for w in aa[0]]]]
    assert vals[0]==vals[1],vals
    return dict(two_independent_leg_lifts=list(map(str,vals[0])),common_shift=list(map(str,vals[2])),
                common_shift_defect=[str(b-a) for a,b in zip(vals[0],vals[2])])
if __name__=='__main__':controls();print(json.dumps(tests(),indent=1))

