"""Adapt the trace basis and sixth charge to the recoil so that the free screened metric disappears individually on four normalized hard pairs."""
from charged_lift_wedge import *
from clebsch_angular_nodes import build,nodal,allplanes
from hashlib import sha256
def free(o,v,theta,rho):
    k=hc.geom()[9-o];spin=sums(*((a*b,lower_spin(o,j,(i,4))) for i,a in enumerate(theta) for j,b in enumerate(v) if a and b))
    B={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(rho) if x}
    ep=sums((-1,G['slash'](B,{0:Q(1)})))
    H,C=physical(k,*G['q_odd'](vec(k),ep,spin))
    return H,C
def quot(k,C):
    # Project L onto D along k, and identify Ann(k) with D* by restriction.
    ans={}
    for i,j,l in product(range(4),range(4),range(4)):
        if j>=l:continue
        f=(1<<(5+j))|(1<<(5+l))
        v=C.get((1<<i)|f,0)-Q(k[i],k[4])*C.get(16|f,0)
        if v:ans[i,j,l]=v
    return ans
def vals(a,th,rho):
    u=[sum(x*y for x,y in zip(a,th))*v-sum(x*y for x,y in zip(a,rho))*w for w,v in zip(th,rho)]
    K={(j,l):th[j]*rho[l]-th[l]*rho[j] for j,l in combinations(range(4),2)}
    A={(i,j,l):a[i]*x for (j,l),x in K.items() for i in range(4)}
    B={(i,j,l):int(i==j)*u[l]-int(i==l)*u[j] for i,j,l in A}
    return u,A,B
def constants(o):
    k=hc.geom()[9-o];eq=[];rhs=[];g=None
    for j,l in product(range(4),repeat=2):
        v=tuple(Q(i==j) for i in range(4));th=tuple(Q(i==l) for i in range(4))
        for rho in BAS:
            H,C=free(o,v,th,rho);z=quot(k,C);u,A,B=vals(v,th,rho)
            for i,x in enumerate(u):
                h=H.get((i+5,10),0)
                if x and g is None:g=Q(h,x)
                assert h==(g or 0)*x
            for key in A:
                eq.append([A[key],B[key]]);rhs.append(z.get(key,0))
    R,cols=small_rref([r+[v] for r,v in zip(eq,rhs)],2);assert cols==[0,1] and all(not any(z) for z in R[2:])
    a,b=R[0][-1],R[1][-1];assert a and g
    return g,a,b
def chart(d):
    # The second recoil is on the common regular affine section. Choose the closest small integer shear with the required transverse two-plane.
    H=(4,2,2,3);base=(21,15,-19);Bs=np.array(BAS,np.int64);p0=np.array(base)@Bs
    P,_,_=allplanes(d);hyp=np.unique(np.vstack([z for z,de in P]),axis=0)
    for radius in range(1,60):
        ok=False
        for dx,dy in product(range(-radius,radius+1),repeat=2):
            if max(abs(dx),abs(dy))!=radius:continue
            coef=np.array((21,15+dx,-19+dy),np.int64);p=coef@Bs
            if p[2]*p0[3]==p[3]*p0[2] or not np.all(hyp@coef):continue
            ok=True;break
        if ok:break
    assert ok
    p0,p=tuple(map(int,p0)),tuple(map(int,p))
    rhos=[p0,p];theta=[(1,0,0,0),(0,2,0,0)]
    vs=[(0,-Q(p0[2],p0[1]),1,0),(0,-Q(p0[3],p0[1]),0,1),(-Q(p[2],p[0]),0,1,0),(-Q(p[3],p[0]),0,0,1)]
    R,cols=small_rref([[Q(v) for v in row]+[Q(i==j) for j in range(4)] for i,row in enumerate(vs)],4);assert len(cols)==4
    dual=list(zip(*(r[4:] for r in R)))
    assert [[sum(a*b for a,b in zip(u,v)) for v in vs] for u in dual]==[[int(i==j) for i in range(4)] for j in range(4)]
    low=min(Q(int(abs(z@co).min()),de) for z,de in P for co in (base,coef))
    for j,v in enumerate(vs):
        th,r=theta[j//2],rhos[j//2]
        assert sum(a*b for a,b in zip(th,H))==4 and not sum(a*b for a,b in zip(v,th)) and not sum(a*b for a,b in zip(v,r))
        for o in range(2):
            h,c=free(o,v,th,r);assert not h and quot(hc.geom()[9-o],c)
    return rhos,theta,vs,dual,low
def main():
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes())
    for o in range(2):print('orientation',o,'horizontal metric, direct and trace form coefficients',list(map(str,constants(o))),flush=True)
    rr,T,V,U,low=chart(d);print('regular rhos',rr,'theta',T,'v rows',[[str(w) for w in z] for z in V],'dual rows',[[str(w) for w in z] for z in U],'min abs squared mass',2*low,flush=True)
if __name__=='__main__':main()
