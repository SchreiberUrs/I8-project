"""Normal jets of the geometric four-dimensional section in a fixed light-cone lightlike degeneration."""
from itertools import combinations
from math import comb,prod
import json,sys,numpy as np
import geometric_trace_map as M
import geometric_flag_basis as F
import three_dimensional_trace as H
root=F.root
def oper(rec,d,p):
    states=[]
    for r in rec:
        a,b=r['a'],r['b']
        for h in range(r['geometric_multiplicity']):
            for j,w in enumerate(M.B.basis(a,b,h)):
                v=M.B.broken(w)
                for i in range(1,d+1):
                    v=M.B.summed([(1,M.B.broken(M.B.broken(v))),(-4*i*i,v)])
                norm=pow(comb(a-b,j),-1,p)
                states.append({i:norm*x%p for i,x in v.items()})
    ids=sorted(set().union(*states));A=np.array([[v.get(k,0) for v in states] for k in ids],dtype=np.int64)
    if not len(A):return np.zeros((0,len(states)),dtype=np.int64),[]
    _,_,sel=M.rr(A,p)
    return A[sel],[ids[i] for i in sel]
def jetdata(f,p):
    L=H.frame(np.array(f['A']),f['v'],p);s,l,b=H.kinematics(L,p);m=int(b[0,0]);assert m
    wp=(np.array(f['xi_weights'])@l%p)*H.sgn%p
    assert not np.any(L@wp%p)
    e0=(l[0]+l[-1])%p;e1=(l[0]-l[-1])*pow(2*m,-1,p)%p
    d0=e1*H.sgn;d1=e0*H.sgn
    T=L*H.sgn
    g=np.array([L[0,i]*L[1,j]-L[0,j]*L[1,i] for i,j in H.edges])%p
    U4=[H.parity(z+t)*g[H.Ei[t]] for z in F.minors[4] for t in [tuple(sorted(set(range(6))-set(z)))]]
    def part(T2):
        sq=(T[0,:,None]*T2[None,:]-T2[:,None]*T[0,None,:])%p
        v=np.zeros((20,6),dtype=np.int64)
        for k,(i,j,h) in enumerate(H.tri):v[k,[i,j,h]]=sq[[j,h,i],[h,i,j]]
        U2=np.array([sq[i,j] for i,j in H.edges])
        # Coefficient of projected det E(t) in the normalized base frame.
        ij=next((i,j) for (i,j),z in zip(H.edges,g) if z)
        i,j=ij;z=0
        for h,k in H.edges:
            if len({i,j,h,k})<4:continue
            ls=(h,k,i,j);c=tuple(sorted(set(range(6))-set(ls)))
            z+=(int(d0[h])*int(d1[k])-int(d0[k])*int(d1[h]))*H.parity(ls+c)*int(sq[c])
        scale=z*pow(int(g[H.Ei[ij]]),-1,p)%p
        return U2,v@d0%p,v@d1%p,scale,g*U2%p
    a=part(T[1]);da=part(wp)
    assert a[3]==p-1
    return a,da,np.array(U4)%p
def series_product(a,b,d,p):
    return [sum(a[i]*b[k-i] for i in range(k+1))%p for k in range(d+1)]
def invseries(a,d,p):
    z=[pow(int(a[0]),-1,p)]
    for k in range(1,d+1):z.append((-z[0]*sum(a[i]*z[k-i] for i in range(1,k+1)))%p)
    return z
def source(a,da,d,p):
    def lin(v,dv,t):
        return [v,dv]+[0]*max(0,t-1) if t else [v]
    t=np.arange(9,dtype=np.int64);u0=(a[1][None,:]+t[:,None]*a[2][None,:])%p;u1=(da[1][None,:]+t[:,None]*da[2][None,:])%p
    out=np.zeros(9,dtype=np.int64)
    for A in H.tri:
        if A[0]:continue
        C=tuple(sorted(set(range(6))-set(A)))
        sets=[[lin(int(a[4][H.Ei[z]]),int(da[4][H.Ei[z]]),d) for z in combinations(q,2)] for q in (A,C)]
        mass=[sum(z[i] for z in sets[0])%p for i in range(d+1)]
        q=[0]*(d+1)
        for x,y,z in sets:
            mul=lambda v,w:series_product(v,w,d,p)
            prod3=mul(mul(x,y),z)
            pairs=[(u+v+w)%p for u,v,w in zip(mul(x,y),mul(y,z),mul(z,x))]
            q=[(a1+2*b1-c1)%p for a1,b1,c1 in zip(q,prod3,mul(mass,pairs))]
        q=series_product(q,invseries(mass,d,p),d,p)
        for v in (A,C):
            i=H.Ti[v];u=lin(u0[:,i],u1[:,i],d)
            for _ in range(4):q=series_product(q,u,d,p)
        out=(out+q[d])%p
    return M.vander(8,p)@out%p
def waves(rec,f,d,p):
    a,da,U4=jetdata(f,p);aa=d+1
    out=[];icol=0
    for r in rec:
        n,b,A=r['n'],r['b'],r['a'];k=A-b
        t=np.arange(k+1,dtype=np.int64)[:,None]
        w={2:a[0][None,:],3:(a[1][None,:]+t*a[2][None,:])%p,4:U4[None,:]}
        dw={2:da[0][None,:],3:(da[1][None,:]+t*da[2][None,:])%p}
        q=[];mat=M.vander(k,p)
        for tab in r['tableaux']:
            T=tuple(map(tuple,tab));jet=[F.sym_table(T,n)[None,:].astype(np.int64)]+[0]*d
            for v in T:
                h=len(v);m=F.maps[v];r0=w[h][:,m]
                if h in dw:
                    r1=dw[h][:,m];jet=[jet[0]*r0%p]+[(jet[j]*r0+jet[j-1]*r1)%p for j in range(1,aa)]
                else:jet=[x*r0%p for x in jet]
            z=sum((comb(b,j)*pow(int(a[3]),b-j,p)*pow(int(da[3]),j,p)%p)*jet[d-j] for j in range(min(d,b)+1))
            s=z.sum(axis=1)%p
            if k and len(s)==1:s=np.repeat(s,k+1)
            q.append(mat@s%p)
        for h in range(r['geometric_multiplicity']):
            z=np.zeros((k+1,97),dtype=np.int64);z[:,icol:icol+len(q)]=np.array(q).T;icol+=len(q)
            if (A,b)==(8,0):z[:,-1]=-source(a,da,d,p)%p
            out.extend(z)
    return np.stack(out)
def main(dmax):
    recs=json.loads((root/'geometric-flag-basis.json').read_text())
    fs=json.loads((root/'four-flag-trace-certificate.json').read_text())['fixtures']
    p=1009;allm=[];out=[]
    for d in range(dmax+1):
        D,_=oper(recs,d,p);print('order',d,'residual inadmissible rank',len(D),flush=True)
        for i,f in enumerate(fs):
            w=waves(recs,f,d,p)
            if not d:assert np.array_equal(w,M.components(recs,f,p))
            allm.append(D@w%p)
        R,pi,rows=M.rr(np.vstack(allm),p)
        print('cumulative',d,'rank',len(pi),'RHS pivot',96 in pi,flush=True)
        out.append(dict(order=d,fibre=len(D),rank=len(pi),pivots=pi,independent_rows=rows))
    (root/f'geometric-radial-{dmax}.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':main(int(sys.argv[1]))
