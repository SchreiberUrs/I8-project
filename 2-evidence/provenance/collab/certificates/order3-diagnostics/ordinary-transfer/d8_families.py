"""Ordinary seven-wave Witt soft charts and exact physical six-wave scalar cut inputs."""
from pathlib import Path
from itertools import combinations
from random import Random
from fractions import Fraction as Q
from math import prod
import json
out = Path(__file__).resolve().parent
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def add(*v): return tuple(map(sum,zip(*v)))
def sc(c,v): return tuple(c*x for x in v)
def sub(v,w): return add(v,sc(-1,w))
def det(rows):
    a=[list(map(Q,r)) for r in rows]; d=1
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:return 0
        if j!=i:a[j],a[i]=a[i],a[j]; d=-d
        t=a[i][i];d*=t
        for j in range(i+1,len(a)):
            c=a[j][i]/t;a[j]=[x-c*y for x,y in zip(a[j],a[i])]
    return d
def draw(rng):return tuple(rng.randrange(-3,4) for _ in range(5))
def tangent(rng,h):
    p=next(i for i,x in enumerate(h) if x); z=draw(rng)
    return sub(sc(h[p],z),tuple(dot(h,z) if j==p else 0 for j in range(5)))
def harddual(rng,h):
    vs=[tangent(rng,x) for x in h[:-1]]
    while True:
        k=rng.randrange(5);z=tangent(rng,h[k]);m=dot(h[-1],z)
        if m:break
    # Clear the denominator while retaining zero total and all transversality.
    corr=dot(h[-1],add(*vs));vs=[sc(m,v) for v in vs];vs[k]=sub(vs[k],sc(corr,z))
    return vs+[sc(-1,add(*vs))]
def softdual(rng,r,last,vlast):
    # z(r)=0, z(last)=-vlast(r). Pick integrally by using Q for the two pivots.
    for i,j in combinations(range(5),2):
        d=r[i]*last[j]-r[j]*last[i]
        if d:break
    else:raise ValueError("collinear soft tangent and recoil")
    z=list(draw(rng));z[i]=z[j]=0
    a=-dot(r,z);b=-dot(vlast,r)-dot(last,z)
    z[i]=Q(a*last[j]-b*r[j],d);z[j]=Q(r[i]*b-last[i]*a,d)
    return tuple(z)
zero=(0,)*5
allcuts=list(combinations(range(7),2))+list(combinations(range(7),3))
pairs=list(combinations(range(7),2))
def linmass(h,dh,w,dw,I):
    a,b,c,d=[add(*(z[i] for i in I)) for z in (h,dh,w,dw)]
    assert dot(b,d)==0
    return dot(a,c),dot(a,d)+dot(b,c)
def jetmul(x,y):return (x[0]*y[0],x[0]*y[1]+x[1]*y[0])
def jetadd(*x):return tuple(map(sum,zip(*x)))
def jetneg(x):return (-x[0],-x[1])
def jetdiv(x,y):
    if y[0]==0:
        assert x[0]==0 and y[1];return Q(x[1],y[1]),0
    return Q(x[0],y[0]),Q(x[1]*y[0]-x[0]*y[1],y[0]**2)
def scalarjets(ms):
    p=list(combinations(range(6),2));tr=list(combinations(range(6),3))
    S=jetadd(*(jetmul(jetmul(ms[i,j],ms[i,j]),ms[i,j]) for i,j in p))
    T=jetadd(*(jetmul(jetmul(ms[i,j],ms[i,k]),ms[j,k]) for i,j,k in tr))
    return jetadd(sc(Q(64,3),S),sc(128,T)),jetadd(sc(Q(100,63),S),sc(Q(60,63),T))
def scalar(ms):
    S=sum(m**3 for m in ms.values())
    T=sum(ms[i,j]*ms[i,k]*ms[j,k] for i,j,k in combinations(range(6),3))
    return Q(64,3)*S+128*T,(100*S+60*T)/63
def polyvalue(points,x):
    return sum(y*prod(Q(x-u,t-u) for u,_ in points if u!=t) for t,y in points)
def pack(x):
    if isinstance(x,dict):return {k:pack(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [pack(v) for v in x]
    return str(x) if isinstance(x,Q) and x.denominator!=1 else int(x)
def chart(rng,H,V,U,r):
    h=[zero]+H;v=[zero]+V;u=[zero]+U
    share=Q(2,5)
    def split(w):
        a=softdual(rng,r,H[-2],sc(share,w[-2]))
        b=softdual(rng,r,H[-1],sc(1-share,w[-1]))
        return [add(a,b)]+[zero]*4+[sc(-1,a),sc(-1,b)]
    dv=split(V);du=split(U)
    dh=[r]+[zero]*4+[sc(-share,r),sc(share-1,r)]

    def xs(a,b,s):return [add(p,sc(s,q)) for p,q in zip(a,b)]
    for s in (0,1,2):
        a,b,c=xs(h,dh,s),xs(v,dv,s),xs(u,du,s)
        assert add(*a)==add(*b)==add(*c)==zero and all(not dot(x,y) and not dot(x,z) for x,y,z in zip(a,b,c))
    def masses(I):return linmass(h,dh,v,dv,I),linmass(h,dh,u,du,I)
    at=Q(1)
    dirs=[masses(I) for I in allcuts]
    if any(not (z[0]+at*z[1]) for _,z in dirs):return
    roots=[-Q(y[0]+at*y[1],z[0]+at*z[1]) for y,z in dirs]
    if len(set(roots))!=56:return
    signed=[]
    for I in pairs:
        y,z=masses(I)
        if z==(0,0) or (z[0]==0 and y[0]!=0):return
        rat=jetdiv(y,z);cl=[(i,) for i in range(7) if i not in I]+[I]
        ms={};groups={}
        for i,j in combinations(range(6),2):
            G=cl[i]+cl[j];g,k=masses(G)
            groups[i,j]=G
            ms[i,j]=sc(2,jetadd(g,jetneg(jetmul(rat,k))))
        for i in range(6):assert jetadd(*(ms[min(i,j),max(i,j)] for j in range(6) if j!=i))==(0,0)
        E,C=scalarjets(ms)
        # Independent seven-node rational reconstruction on ordinary momenta.
        # Daughter pair masses have deg <=2 over a shared linear denominator.
        den=(1,0) if z[0]==0 else z
        def sample(s):
            a,b,c=xs(h,dh,s),xs(v,dv,s),xs(u,du,s)
            k=add(*(a[i] for i in I));d=dot(k,add(*(c[i] for i in I)))
            if not d:return
            t=-Q(dot(k,add(*(b[i] for i in I))),d)
            w=[add(x,sc(t,y)) for x,y in zip(b,c)]
            mass={p:2*dot(add(*(a[j] for j in G)),add(*(w[j] for j in G))) for p,G in groups.items()}
            v0=scalar(mass)
            return sc((den[0]+s*den[1])**3,v0)
        points=[[],[]]
        for s in range(1,11):
            f=sample(s)
            if f is None:continue
            for i in range(2):points[i].append((s,f[i]))
            if len(points[0])==8:break
        for vals,jt in zip(points,(E,C)):
            assert polyvalue(vals[:-1],vals[-1][0])==vals[-1][1]
            x=polyvalue(vals[:-1],0)
            dx=sum(y*prod(Q(-u,t-u) for u,_ in vals[:-1] if u!=t)*sum(Q(-1,u) for u,_ in vals[:-1] if u!=t) for t,y in vals[:-1])
            assert jetdiv((x,dx),(den[0]**3,3*den[0]**2*den[1]))==jt
        signed.append(dict(cut=I,root_jet=jetneg(rat),outer_per_c=E,explicit_central_per_c=C))
    return dict(direction=r,hard_velocity=dh,dual_velocity_v=dv,dual_velocity_u=du,cuts=signed,roots_at_one=roots)
def build():
    rng=Random(1611202620);families=[]
    for f in range(3):
        while True:
            H=[draw(rng) for _ in range(5)]
            if det(H):
                H.append(sc(-1,add(*H)));V=harddual(rng,H);U=harddual(rng,H)
                # At the soft limit all six hard pair and triple cut tests are ordinary.
                dims=list(combinations(range(6),2))+[I for I in combinations(range(6),3) if 0 in I]
                slopes=[(dot(add(*(H[i] for i in I)),add(*(V[i] for i in I))),dot(add(*(H[i] for i in I)),add(*(U[i] for i in I)))) for I in dims]
                if all(b for a,b in slopes) and len(set(Q(a,b) for a,b in slopes))==25:break
        charts=[]
        while len(charts)<5:
            r=draw(rng)
            if not any(r):continue
            if len(charts)==4 and not det([c['direction'] for c in charts]+[r]):continue
            try:c=chart(rng,H,V,U,r)
            except ValueError:continue
            if c:charts.append(c)
        families.append(dict(family=f+1,hard=H,dual_v=V,dual_u=U,hard_minor=det(H[:5]),soft_basis_minor=det([c['direction'] for c in charts]),tangents=charts))
    result=dict(soft_label=0,recoil_labels=[5,6],normalization="per c; lambda=t_E=1 sets c=3/10",families=families)
    (out/'d8-ordinary-cut-input.json').write_text(json.dumps(pack_result(result),separators=(',',':')))
    for f in families:
        print(f['family'],f['hard_minor'],f['soft_basis_minor'],f['tangents'][0]['cuts'][0],flush=True)
def pack_result(x):
    if isinstance(x,str):return x
    if isinstance(x,dict):return {k:pack_result(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)):return [pack_result(v) for v in x]
    return pack(x)
if __name__=='__main__':build()

