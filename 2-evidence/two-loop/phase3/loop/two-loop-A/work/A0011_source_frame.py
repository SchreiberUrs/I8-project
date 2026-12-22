"""Balanced four-soft source kinematics and its first physical normal derivative.
One common fifth direction is used for the single raised transverse velocity."""
from A0010_Qgeom import Exact, R, cut
from A0010_angular import O,J
from A0010_verify_matrix import W,read,controls
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import numpy as np,json
def complement(v,F):
    if F.h(v[0]):return (0,F.const(1)/v[0])
    if F.h(v[1]):return (-F.const(1)/v[1],0)
    raise ValueError('zero hard or soft spinor direction')
def block(l,r,n,F,gauge=0):
    a=[x+gauge*y for x,y in zip(complement(r,F),r)]
    b=[x-gauge*y for x,y in zip(complement(l,F),l)]
    return np.array([[l[0],n*b[0]],[l[1],n*b[1]],[n*a[0],r[0]],[n*a[1],r[1]]],dtype=object)
def data(rs,xi,sc,raised,tau,F,hardscale=1,gauge=0):
    h0=((hardscale,0),(0,hardscale),(-hardscale,-hardscale))
    ell=[(x,1) for x in xi];one=(1,0)
    recoil=[sum(s*q[k] for s,q in zip(sc,rs))/3 for k in (0,1)]
    hard_r=[[q[k]-recoil[k] for k in (0,1)] for q in h0]
    hard_l=[list(one) for _ in h0]
    for a in (0,1):
        A,B=[sum(s*(one[a]-l[a])*r[k] for s,l,r in zip(sc,ell,rs))/hardscale for k in (0,1)]
        for g,inc in zip(hard_l,((2*A-B)/3,(2*B-A)/3,-(A+B)/3)):g[a]+=inc
    src=[block(l,r,tau if j==raised else F.const(0),F,gauge) for j,(l,r) in enumerate(zip(ell,rs))]
    base=[block(l,r,-tau*sc[raised]/3,F,gauge) for l,r in zip(hard_l,hard_r)]+[z.copy() for z in src]
    for i,s in enumerate(sc):base[i+3][:,1]=base[i+3][:,1]*s
    return src,base
def root(src,base,sc,j,i,theta,direction,F):
    t=sc[j-3];s=sc[i-3] if i>=3 else F.const(1)
    v,w=(src[j-3]@np.array([[1,0],[theta,1]],dtype=object)).T
    u=np.array(direction,dtype=object);a=v@O;ix=next(k for k,x in enumerate(a) if F.h(x))
    u[ix]-=F.const(a@u)/a[ix];assert not v@O@u
    for ids in ((0,1),(1,2),(2,0)):
        vec=[];cs=[]
        for k in ids:
            p,q=base[k].T;x,y=v@O@p,v@O@q;vec.append(q*x-p*y);cs.append((x,y))
        try:coef=F.solve3(np.column_stack((*vec,v)),-u)
        except ValueError:continue
        break
    else:raise ValueError('no compensator')
    shifts=[0*z for z in base]
    for k,c,xy in zip(ids,coef,cs):shifts[k]=np.outer(v,xy)*c
    def at(k,z):return base[k]+shifts[k]*(t*z)
    def emitter(z):return src[i-3] if i>=3 else at(i,z)
    m=cut.mass(np.column_stack((v,w)),emitter(0));dp=cut.mass(np.column_stack((v,w+u)),emitter(1))-m
    if not F.h(m) or not F.h(dp):raise ValueError('nonunit mass or slope')
    z=-F.const(m)/dp;bi=emitter(z);assert not cut.mass(np.column_stack((v,w+u*z)),bi)
    _,k0,k1=F.solve3(np.column_stack((v,bi)),w+u*z)
    if i>=3 and not F.h(k1):raise ValueError('rank-one chart')
    g=np.array([[k0,-1/k1],[k1,0]] if i>=3 or not F.h(k0) else [[k0,0],[k1,1/k0]],dtype=object)
    a,c=(bi@g).T;keep=[k for k in range(7) if k not in (j,i)]
    L=np.column_stack((a,c*s-v*t,*[x for k in keep for x in at(k,z).T]))
    assert not np.any(L@cut.JL@L.T)
    return z,-(v@O@c)**2/m,L
def coefficients(x):
    return list(map(str,R.const(x).v))
def main():
    controls();R.D=(1,);e=R.variable(1)
    q=read(W/'A0011-balanced.json')['frames'];bb=W.parents[1]/'two-loop-B/work'
    b7=read(bb/'B7-longitudinal-duals.json')
    # Check direct pairing to the matrices as serialized, including each separated polarization.
    from collections import Counter
    def key(v,y):return tuple(map(tuple,v)),tuple(map(tuple,y))
    frames=Counter(key(z['V'],z['Y']) for z in q)
    for row in b7['tests']:
        for term in row['terms']:
            k=key(term['linear'][:2],term['constant'][2:]);assert frames[k];frames[k]-=1
    assert sum(frames.values())==1
    XI=[Q(i) for i in (0,2,-1,3)];rs=[(1,3),(2,-3),(3,1),(-1,2)]
    sc=list(map(R.const,map(Q,(2,3,5,7))));checks=[];count=0
    for raised in range(4):
        src,v=data(rs,XI,sc,raised,e,Exact)
        _,gau=data(rs,XI,sc,raised,e,Exact,gauge=2)
        mom=[h@J@h.T for h in v]
        assert not np.any(sum(mom)) and all(not z[0,1]-(-z[2,3]) for z in mom)
        assert all(np.array_equal(z,t@J@t.T) for z,t in zip(mom,gau))
        assert [coefficients(z[0,1])[1] for z in mom]==[str(-Q(str(sc[raised].v[0]))/3)]*3+[str(sc[raised].v[0] if k==raised else 0) for k in range(4)]
        for i,j in combinations(range(7),2):
            assert not R.const(cut.mass(v[i],v[j])).v[1];count+=1
        vals=[]
        for j in range(3,7):
            for i in range(7):
                if i==j:continue
                for theta,d in [(1,(2,3,-1,4)),(2,(3,-2,4,1)),(3,(1,3,5,-2)),(0,(3,2,-4,7))]:
                    try:z,p,L=root(src,v,sc,j,i,theta,d,Exact)
                    except (ValueError,ZeroDivisionError,StopIteration):continue
                    vals.append([j,i,theta,d,coefficients(z),coefficients(p)])
                    break
        assert len(vals)>=16 and any(Q(p[1]) for j,i,t,d,z,p in vals)
        checks.append(dict(raised=raised,angular_roots=vals))
    return dict(separated_B7_polarizations=36,B6_extra_high_slot=1,planar_pair_mass_derivatives_zero=count,
                source_root_derivatives=checks,sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'A0011-balanced.json',bb/'B7-longitudinal-duals.json',W/'A0010_modcut.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
