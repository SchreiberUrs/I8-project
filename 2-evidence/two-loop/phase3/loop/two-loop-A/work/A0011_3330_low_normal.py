"""Five-plane holomorphic contour for the raised-high 3330 low graviton.
The normal derivative is taken on one compact normal and then traced.
Rescale the formal normal by the raised-high scale before computing the
emitter rotation, so every scalar division has an invertible constant."""
from A0011_3330_low_y import run as theorem,central,read,W,bw,controls,digest
from A0011_source_frame import block,complement
from A0011_low_mhv import frames,br,add,mul
from A0011_normal_radial import minors,cut,F,pa,pb,np
from types import FunctionType
frames=FunctionType(frames.__code__,dict(frames.__globals__,F=F))
from A0011_higher_blocks import red,P
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
import json
INDEX={q:i for i,q in enumerate(combinations(range(14),7))}
def makecut(i,beta,rs):
    F.setring((2,2,1,1));t,s,e,y=[F.var(j) for j in range(4)];zero=F.const(0);one=F.const(1)
    sc=[t,s,zero,zero];xi=list(central.XI);xi[1]+=y;eta=s*e
    def geom(z):
        l,r=frames(sc,rs,xi,z,beta);return l,r
    def angle(z):
        l,r=geom(z);return br(l[3],l[i])
    a=angle(zero);p=angle(one);m=angle(-one);b=(p-m)/2;c=(p+m)/2-a;assert F.h(b) and not F.h(c)
    z=-a/b
    for _ in range(4):z-=angle(z)/(b+2*c*z)
    assert not angle(z) and F.h(z)
    l,r=geom(z);h=next(k for k in range(2) if F.h(l[3][k]));rho=F.const(l[i][h])/l[3][h]
    assert all(not (a-b*rho) for a,b in zip(l[i],l[3]))
    n=[-s*eta/3]*3+[zero,eta,zero,zero]
    un=[block(a,b,v,F) for a,b,v in zip(l,r,n)]
    base=[u.copy() for u in un]
    for g,ss in zip(range(3,7),sc):base[g][:,1]*=ss
    assert not np.any(sum(p@cut.J@p.T for p in base))
    si=s if i==4 else one;d=br(r[3],r[i]);assert F.h(d)
    # Solve rho*alpha*r_s=normal_comp_i + beta_i*r_i on the common line.
    v=complement(r[i],F);alpha=n[i]*br(v,r[i])/(rho*d)
    bi=(e if i==4 else n[i])*br(v,r[3])/d  # beta_i/s_i
    assert all(not (rho*alpha*h-n[i]*a-si*bi*k) for h,a,k in zip(r[3],v,r[i]))
    shared=np.concatenate((np.array(l[3],object),np.array([alpha*a for a in r[3]],object)))
    assert not np.any(un[i][:,0]+un[i][:,1]*(si*bi)-shared*rho)
    keep=[k for k in range(7) if k not in (3,i)]
    L=np.column_stack((shared,base[3][:,1]+base[i][:,1]*rho,*[base[k] for k in keep]))
    assert not np.any(L@cut.JL@L.T)
    R,K=F.dar(L,cut.JL);dd=np.column_stack((cut.JL@L.T,K))
    ix=[2*k+int(k in (2,4,5,6)) for k in range(7)]
    # Marked first row only. The unused marked second row may be set to zero.
    X=np.zeros((14,13),object);X[6,0]=X[6,1]=1
    X[2*i,0]=-1/rho;X[2*i+1,0]=-bi/rho;X[2*i+1,2]=rho
    for a,g in enumerate(keep):X[2*g:2*g+2,3+2*a:5+2*a]=np.eye(2,dtype=int)
    D=F.pack(np.column_stack((X[:,0],X[:,1:]@dd)))
    V=minors(D);u=V[:,INDEX[tuple(ix)]];ix[4]-=1;v=V[:,INDEX[tuple(ix)]]
    pre=-si*rho**2*d/(z*(b+2*c*z))
    def pair(a,b):return ((F.mul(a[:,pa],b[:,pb])+F.mul(a[:,pb],b[:,pa]))%P*pow(2,-1,P))%P
    U=pair(u,u);V=pair(u,v)
    def prepare(a,b):
        return F.mul(F.mul(a[:,:,None],b[:,None,:]).reshape(F.N,441),pre.v)
    return L,R,prepare(U,U),prepare(U,V)
def run(beta,rs):
    sums=np.zeros((2,2),np.int64);roots=[]
    for i in (0,1,2,4):
        controls();L,R,a,b=makecut(i,beta,rs);H=central.fast(central.covariants(L,R));rr=[]
        for h,w,deg in [(0,a,(2,1,0,1)),(1,b,(2,2,1,0))]:
            v=F.mul(w[:,None,:],H).sum(axis=-1)[F.coords.index(deg)]%P
            # Four equivalent raised-high exterior words; trace seven compact
            # normals at the 4D base. z6 is -tau in this unit frame.
            if h:v=v*(-28)*pow(6,-1,P)%P
            sums[h]=(sums[h]+v)%P;rr.append(v.tolist())
        roots.append(dict(emitter=i,values=rr))
    assert sums[0].tolist()==list(map(red,theorem(rs,2)[2]))
    return sums.tolist(),roots
if __name__=='__main__':
    controls();rs=[(4,-3),(4,-4),(2,3),(-1,2)];a,aa=run(1,rs);b,bb=run(-2,rs);assert a==b,(a,b)
    print(json.dumps(dict(prime=P,hard_rays=rs,longitudinal_and_normal=a,total=[int((x+y)%P) for x,y in zip(*a)],
       contours=[aa,bb],sha256={p.name:digest(p) for p in (Path(__file__),W/'A0011-3330-low-y.json',W/'A0011-normal-metric.json',
       W/'A0011_normal_radial.py',bw/'B7-3330-high.json')}),indent=1))
