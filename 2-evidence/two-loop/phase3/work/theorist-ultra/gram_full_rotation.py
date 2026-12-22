"""Charge zero, one and two in the single-residual-label supergraviton yield all mixed rotation conditions."""
from gram_mixed_rotation import *
from itertools import product
def run(save,P):
    src=ROOT/'gram-symplectic-bound.json';allr=load(src)['rows'];out=[];ii=next(v for v in range(2,P) if v*v%P==P-1)
    # Columns express unit real coordinate directions in (a,b,c,d,e).
    C=np.array([[1,ii,0,0,0],[1,-ii,0,0,0],[0,0,1,0,0],[0,0,0,1,ii],[0,0,0,1,-ii]],np.int64)%P
    for ar in allr:
        n=ar['n'];s=n-4;basis,M,inds=polynomial(s,P);coeff={}
        for order in (0,2,3):
            bot=exps(s-order);idx={e:i for i,e in enumerate(bot)}
            vec=list(product(range(5),repeat=order));A=np.zeros((len(vec),len(bot),len(M)),np.int64)
            for j,e in enumerate(basis):
                for i,tri in enumerate(vec):
                    a=list(e);f=1
                    for u in tri:f*=a[u];a[u]-=1
                    if f:A[i,idx[tuple(a)]]+=f*M[:,j]
            coeff[order]=(A,bot)
        def jet(x,order):
            A,bot=coeff[order];v=np.array([prod(pow(int(a),b,P) for a,b in zip(x,z))%P for z in bot],np.int64);return v@A%P
        def kron(a,b):return np.kron(a,b)%P
        def pair(u,v):return C@(u%P)%P@C.T%P if v is None else np.outer(C@u%P,C@v%P)%P
        res=[];maxima={};details=[]
        for axis,ells in ((2,[0]),(3,list(range(2,2*s+1,2)))):
            rng=Random(911346+n+axis);w=np.eye(5,dtype=np.int64)[axis];R=np.eye(5,dtype=np.int64);R[axis,axis]=-1
            cs={l:couple(s,l,inds,P) for l in ells};cnt={l:len(z) for l,z in cs.items()}
            xs={l:np.array([(i,a,b,c) for i,z in enumerate(row) for a,b,c in z],np.int64).T for l,row in cs.items()}
            def transform(X,Y,E,l):
                col,a,b,c=xs[l];v=(X[:,a]*(E@Y%P)[:,b]%P).sum(axis=0)%P*c%P
                r=np.zeros(cnt[l],np.int64);np.add.at(r,col,v);return r%P
            Bs={sg:pair(np.outer(w,w)+c*np.eye(5,dtype=np.int64),None) for sg,c in ((1,pow(10,-1,P)),(-1,-pow(2,-1,P)))}
            def tangent():
                u=np.array([rng.randrange(1,P) for _ in range(5)],np.int64);u[axis]=0
                v=np.array([rng.randrange(1,P) for _ in range(5)],np.int64);v[axis]=0
                if rng.randrange(2):a=pair(w,u);return (a+a.T)%P
                a=pair(u,v);return (a-a.T)%P
            def randomness():return np.array([rng.randrange(1,P) for _ in range(5)],np.int64)
            rows={(l,b,h):[] for l in ells for b in Bs for h in (1,-1)}
            ks=np.ones((1,1),np.int64)
            for it in range(2*max(cnt.values())+12):
                x=randomness();y=randomness();X=C@x%P;Y=C@y%P
                u0=jet(X,0);v0=jet(Y,0);z0=jet(C@R@y%P,0);w0=jet(C@R@x%P,0)
                u2=jet(X,2);v2=jet(Y,2);u3=jet(X,3);v3=jet(Y,3)
                t1=tangent();t2=tangent();t3=tangent();matrix=kron(kron(t1,t2),t3)
                # Evaluate the three-derivative equation once before taking the SO(3) components.
                v3x=matrix@v3%P
                for l in ells:
                    col,a,b,c=xs[l];v=(u3[:,a]*v3x[:,b]%P).sum(axis=0)%P*c%P
                    cubic=np.zeros(cnt[l],np.int64);np.add.at(cubic,col,v);cubic%=P
                    ev=transform(u0,v0,ks,l);flip=transform(z0,w0,ks,l)
                    for sign,B in Bs.items():
                        one=transform(u2,v2,kron(B,t1),l);two=transform(u2,v2,kron(B,B),l)
                        for orientation in (1,-1):
                            rows[l,sign,orientation].extend([cubic.tolist(),one.tolist(),two.tolist(),((ev-orientation*flip)%P).tolist()])
                if (it+1)%8==0 and all(nmod_mat(W,P).rank()==cnt[l] for (l,sg,ori),W in rows.items()):break
            for l in ells:
                val=[(b,h,cnt[l]-int(nmod_mat(rows[l,b,h],P).rank())) for b in Bs for h in (1,-1)]
                k=max(v for b,h,v in val);maxima[l]=k;details.append([l,cnt[l],val,it+1])
            print(n,axis,[(l,maxima[l]) for l in ells],flush=True)
        out.append(dict(n=n,absolute=maxima[0],native=[maxima.get(l,0) for l in (2,4,6,8,10)],spaces=details))
    data=dict(prime=P,input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'gram_mixed_rotation.py')},arities=out)
    if save:(ROOT/('gram-full-rotation-'+str(P)+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv,next((int(a) for a in sys.argv if a.isdecimal()),65521))
