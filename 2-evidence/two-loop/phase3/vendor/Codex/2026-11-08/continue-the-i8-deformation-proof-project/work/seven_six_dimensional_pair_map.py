"""All-state rank-six 2|5 residue from the dense five-plane body and the 6D cubic."""
from itertools import combinations
from math import prod
import json,random
import numpy as np
import five_full_wave as W
S=W.S;P=W.P;Q=W.Q;L=W.L
def vol(s,a,b):
    M=np.array([s,a,b],dtype=object)
    return np.array([(-1)**(3+i)*S.N.det(M[:,[j for j in range(4) if j!=i]]) for i in range(4)],dtype=object)
def anti(s,a):
    # -i_(s wedge a) vol, so on a primitive five-plane block it equals Omega s wedge Omega a.
    M=np.zeros((4,4),dtype=object)
    for i,j in combinations(range(4),2):
        u=np.eye(4,dtype=int)
        v=-S.N.det(np.array([s,a,u[i],u[j]],dtype=object));M[i,j]=v;M[j,i]=-v
    return M
def comp(t,X):
    k=next(i for i,b in enumerate(t) if b);r=X[k]/t[k]
    assert np.array_equal(np.outer(t,r)-np.outer(r,t),X)
    return r
def coords(M,V):
    _,ix=P.rref(M.T);assert len(ix)==M.shape[1]
    x=P.reverse(M[ix])@V[ix];assert np.array_equal(M@x,V);return x
def split(G,a,sp=1,sm=1):
    O=P.O0[:4,:4];L0=G[:4];s,c=L0[:,0],L0[:,1];b=c-a
    t=vol(s,a,b);ta=comp(t,anti(s,a));tb=comp(t,anti(s,b));assert s@O@a
    p=np.column_stack((s*sp,a/sp,s*sp,b/sp,L0[:,2:]))
    org=O.T@L0
    m=np.column_stack((t*sm,ta/sm,t*sm,tb/sm,org[:,2:]))
    gm=coords(org[:,:2],np.column_stack((t*sm,(ta+tb)/sm)));gp=np.diag([sp,1/sp]).astype(object)
    assert S.N.det(gm)==S.N.det(gp)==1
    J=np.kron(np.eye(7,dtype=int),P.frames.K.J2)
    assert not any((p@J@p.T).flat) and not any((m@J@m.T).flat)
    ranks=[]
    for B in (p,m):
        k=[]
        for i in range(7):
            x,y=B[:,2*i],B[:,2*i+1]
            k.append([x[a]*y[b]-x[b]*y[a] for a,b in combinations(range(4),2)])
        ranks.append(len(P.rref(k)[1]))
    assert ranks==[6,6]
    kk=Q(1)/(sp*sm)
    assert np.array_equal(vol(p[:,0],p[:,1],p[:,3]),kk*m[:,0])
    return p,m,gp,gm,kk
def tests(B,rng,num):
    J=np.kron(np.eye(7,dtype=int),P.frames.K.J2)
    ker=P.kernel(B@J)
    return [np.array([rng.randint(-3,3) for h in ker],dtype=object)@ker for i in range(num)]
def reduce_slot(rows,g,G):
    # A wedge h enforces the differences; row elimination implements full alternating evaluation.
    rows=np.array(rows,dtype=object,copy=True);d=rows[:,0]-rows[:,2]
    i=next((i for i,a in enumerate(d) if a),None)
    if i is None:return 0,[]
    h=(-1)**i*d[i];U=[];J=P.J
    for j,row in enumerate(rows):
        if i==j:continue
        w=row-rows[i]*(d[j]/d[i])
        z=np.concatenate((np.array([w[0],w[1]+w[3]],dtype=object)@P.reverse(g),w[4:]))
        assert not any(G[:4]@J@z)
        # Quotient coordinates of a detector row, in the symplectic basis of G.
        cs=z@J@G[4:].T@(-L.J);rem=z-cs@G[4:]
        assert len(P.rref(np.vstack((G[:4],rem)))[1])==4
        U.append(cs)
    return h,U
def read(data,rows,gs,G,kap):
    A=[reduce_slot(z,g,G) for z,g in zip(rows,gs)];h=-kap**2*prod(a for a,z in A)
    return [h*W.readoct(f,[z for a,z in A]) if h else 0 for f in data]
def full_checks():
    G=S.frame(428);db=json.loads((P.root/'six-five-plane-all-states-428.json').read_text());data=[{int(k):Q(v) for k,v in db[n].items()} for n in ('seed','exchange')]
    p,m,g,u,k=split(G,np.array([Q(x) for x in (2,-3,5,7)]))
    pp,mm,gg,uu,kk=split(G,np.array([Q(x) for x in (2,-3,5,7)]),Q(3,2),Q(-5,3))
    key=[];rng=random.Random(311)
    for n in range(1,6):
        rows=[tests(B,rng,n) for B in (p,p,m,m)]
        x=read(data,rows,[g,g,u,u],G,k)
        mov=[]
        for y,sc in zip(rows,[Q(3,2)]*2+[Q(-5,3)]*2):
            w=np.array(y,dtype=object,copy=True);w[:,[0,2]]*=sc;w[:,[1,3]]/=sc;mov.append(w)
        assert read(data,mov,[gg,gg,uu,uu],G,kk)==x
        for a,B in enumerate((p,p,m,m)):
            rows[a]=np.array(rows[a],dtype=object)
            for i in range(n):rows[a][i]+=B[i%4]*Q(i+2,7)
        assert read(data,rows,[g,g,u,u],G,k)==x
        assert x[0] and bool(x[1])==(n==3)
        key.append(dict(residual_degree=4*n,seed=str(x[0]),exchange=str(x[1])))
    # In a basis adapted to each h, the nonzero residue coefficients can be read directly from the full body.
    def push(m):return sum((1+2*((m>>(4*i))&15))<<(6*i) for i in range(4))
    counts=[len({push(a):-k*k*v for a,v in f.items()}) for f in data]
    out=dict(six_wave_fixture=428,chiral_blocks=[[str(v) for v in r] for r in p],anti_blocks=[[str(v) for v in r] for r in m],right_chiral_change=g.tolist(),right_anti_change=u.tolist(),kappa=str(k),full_cut_coordinates=counts,tests=key)
    (P.root/'seven-six-dimensional-pair-map.json').write_text(json.dumps(out,default=str,indent=1));print('rank-six sewn coordinates',counts,'residual degrees',[z['residual_degree'] for z in key],flush=True)
if __name__=='__main__':full_checks()
