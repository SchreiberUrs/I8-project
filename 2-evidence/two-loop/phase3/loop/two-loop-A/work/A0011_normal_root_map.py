"""Pull a physical sixth-normal pair cut, including its ordinary Ward columns, back to a fixed 5D daughter.
Every non-scalar derivative is a little rotation on an external or on the joined leg."""
from A0011_six_normal import Q,np,J,O,E,inv,normal,little,rays,central,W,digest,controls,Scalars,data,momentum,pf
from A0011_normal_sewing import Dual,du,vol,antis,wdg,det0
from A0010_angular import angular,angular_vector,solve3
from A0011_quintic_covariant import T
from itertools import combinations
from pathlib import Path
import json
def parts(A):return tuple(np.vectorize(lambda x:getattr(du(x),k),otypes=[object])(A) for k in ('a','b'))
def dmat(A,D):return A+D*Dual(0,1)
def rev(g):return np.array([[g[1,1],-g[0,1]],[-g[1,0],g[0,0]]],object)
def align(A,B):
    L=np.column_stack((A,-B));X,Y=parts(L)
    for rr in combinations(range(4),3):
        for cols in combinations(range(4),3):
            Z=X[np.ix_(rr,cols)]
            if det0(Z):break
        else:continue
        break
    else:raise ValueError('rank-deficient split')
    q=next(i for i in range(4) if i not in cols)
    u=np.array([Q(i==q) for i in range(4)],object);du0=u*0
    V=inv(Z);u[list(cols)]=-V@X[list(rr),q];du0[list(cols)]=-V@(Y[list(rr)]@u)
    h=dmat(u,du0);assert not np.any(L@h)
    gs=[]
    for w in (h[:2],h[2:]):
        c=[0,1/w[0]] if du(w[0]).a else [-1/w[1],0]
        gs.append(np.column_stack((w,c)))
    s,a=(A@gs[0]).T;u,b=(B@gs[1]).T;assert np.array_equal(s,u)
    return gs,np.column_stack((s,a+b)),(s,a,b)
def physical(j,i,sc,th,ud):
    src,B0=data(rays(),central.XI,sc,0,Q(0),Scalars)
    _,d0=data(rays(),central.XI,sc,0,Dual(0,1),Scalars)
    sigma=[parts(a)[1] for a in d0]
    for D in sigma:D[2:,0]*=-1
    # The graph direction in the B7 transverse row is minus this positive sigma.
    ss=sc[j-3];g=np.array([[1,0],[th,1]],object);v=src[j-3]@g[:,0];u=angular_vector(v,ud)
    for refs in ((0,1),(1,2),(2,0)):
        try:b,ds=angular(B0,ss,j,g,u,refs)
        except ValueError:continue
        def mass(z):return pf(momentum(b[j]+ds[j]*z)+momentum(b[i]+ds[i]*z))
        m=mass(Q(0));slope=mass(Q(1))-m
        if m and slope:break
    else:raise ValueError('non-unit slope')
    z=-m/slope;B=[a+D*z for a,D in zip(b,ds)];mom=[momentum(a) for a in B]
    assert not np.any(sum(mom)) and not mass(z)
    R=[]
    for h in refs:
        p,q=B0[h].T;R.append(q*(v@O@p)-p*(v@O@q))
    co=solve3(np.column_stack((*R,v)),-u)
    for h,c in zip(refs,co):sigma[h]=(np.eye(4,dtype=int)+ss*z*c*np.outer(v,v@O))@sigma[h]
    d=[-sc[0]/3]*3+[sc[0],0,0,0]
    for a,da,e in zip(B,sigma,d):
        assert np.array_equal(da@J@a.T+a@J@da.T,e*O)
        P=dmat(a,da);M=O.T@dmat(a,-da)
        assert np.array_equal(antis(P[:,0],P[:,1]),wdg(M[:,0],M[:,1]))
    other=[k for k in range(7) if k not in (j,i)]
    A=normal([mom[i]+mom[j],*[mom[k] for k in other]],[d[i]+d[j],*[d[k] for k in other]])
    if A is None:raise ValueError('daughter span below five')
    D=[A@a+b for a,b in zip(B,sigma)]
    return [dmat(a,x) for a,x in zip(B,D)],[dmat(a,-x) for a,x in zip(B,D)],z
def reduce(p,m,j,i):
    oth=[k for k in range(7) if k not in (j,i)];maps=[];check=[];tris=[]
    for bs in (p,m):
        gs,C,trip=align(bs[j],bs[i]);tris.append(trip)
        w=[C,*[bs[k] for k in oth]];base=np.column_stack([parts(x)[0] for x in w])
        Ks=[little(*parts(x)) for x in w];rg=[np.eye(2,dtype=int)-k*Dual(0,1) for k in Ks]
        I=np.eye(14,dtype=int).astype(object);a=I[:,2*j:2*j+2]@gs[0];b=I[:,2*i:2*i+2]@gs[1]
        h=a[:,0]-b[:,0];X=np.column_stack((np.column_stack((a[:,0],a[:,1]+b[:,1]))@rg[0],
                *[I[:,2*k:2*k+2]@R for k,R in zip(oth,rg[1:])]))
        original=T.little(7)@np.column_stack(bs).T;fixed=X@T.little(6)@base.T
        assert np.array_equal(original-fixed,-np.outer(h,trip[2]))
        maps.append((gs,Ks));check.append((h,X,base))
    s,a,b=tris[0];sm=O.T@tris[1][0];den=next(k for k,x in enumerate(sm) if du(x).a)
    vv=vol(s,a,b);kap=vv[den]/sm[den];assert np.array_equal(vv,sm*kap) and du(kap).a
    (gp,kp),(gm,km)=maps;assert all(np.array_equal(a,-b) for a,b in zip(kp,km))
    assert all(np.array_equal(parts(a)[0],parts(b)[0]) and np.array_equal(parts(a)[1],-parts(b)[1]) for a,b in zip(gp,gm))
    assert np.array_equal(check[0][2],check[1][2])
    return dict(cubic_scalar=str(du(-kap*kap).a),cubic_scalar_first=str(du(-kap*kap).b),
        aligned_pair_rotations=[list(map(str,(rev(parts(g)[0])@parts(g)[1]).flat)) for g in gp],
        daughter_little=[list(map(str,k.flat)) for k in kp])
def main():
    controls();rows=[];sc=list(map(Q,(2,3,5,7)))
    for j in (4,5,6):
        for i in range(7):
            if i==j:continue
            for th in (1,-1,2,3):
                for ud in ((2,3,-1,4),(3,2,5,1),(-1,3,2,4)):
                    try:p,m,z=physical(j,i,sc,th,ud);r=reduce(p,m,j,i)
                    except (ValueError,ZeroDivisionError):continue
                    break
                else:continue
                break
            else:raise ValueError((j,i))
            rows.append(dict(mark=j,emitter=i,theta=th,angular=ud,root=str(z),**r))
    assert len(rows)==18;return dict(physical_roots=rows,ward_columns_compared=18*2*14*4,
        inputs={p.name:digest(p) for p in (Path(__file__),W/'A0011-normal-metric.json',W/'A0011_little_operator.py',W/'A0011_normal_sewing.py',W/'A0011_six_normal.py',W/'A0011_source_frame.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
