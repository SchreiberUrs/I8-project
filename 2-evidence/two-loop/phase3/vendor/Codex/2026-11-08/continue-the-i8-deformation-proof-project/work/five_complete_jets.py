"""Principal-part system from the entire 139-dimensional polynomial five-plane contact space."""
from functools import cache
from itertools import permutations,combinations
import sys,json,numpy as np
import five_chain_basis as C
import five_pure_angular as A
import five_angular_fibre as E
import five_angular_frames as K
import geometric_trace_map as M
from three_dimensional_trace import tri,edges,Ei,Ti,parity
root=C.root
def tables():
    pure=json.loads((root/'five-pure-bose.json').read_text())
    simple={r['i']:[[('s',z) for z in es]+[('T',z) for z in ts] for es,ts in r['tabs']] for r in pure}
    spin=json.loads((root/'five-spin-basis.json').read_text())['tableaux']
    cent=[(i,t) for i in range(5) for t in (simple[i] if i<=1 else json.loads((root/f'five-chain-basis-{i}.json').read_text())['tableaux'])]
    res=[[(0,t) for t in simple[0]],[(4,t) for t in spin],cent,[(4,t) for t in spin],[(0,t) for t in simple[0]]]
    return [[(i,tuple(C.canon(t))) for i,t in t0] for t0 in res]
def conv(a,b,op,p):
    return [sum(op(a[i],b[k-i]) for i in range(k+1))%p for k in range(len(a))]
def mm(a,b):return a@b
def times(a,b):return a*b
def jets(u,d,p,t0=0):
    U,K0,D=u
    L=[(U[0]+t0*U[1]+t0*t0*U[2])%p,(U[1]+2*t0*U[2])%p,U[2],0*U[2]][:d+1]
    ik=K.inverse(L[0]@K0,p);h=[]
    for k in range(d+1):
        h.append(ik@(L[k]@D-sum(L[i]@K0@h[k-i] for i in range(1,k+1)))%p)
    R=[((D if k==0 else 0)-K0@z).T@K.Ji.T%p for k,z in enumerate(h)]
    return L,R
def blocks(Z,p):
    a=[z[:,::2].T for z in Z];b=[z[:,1::2].T for z in Z]
    return conv(a,b,lambda u,v:u[:,:,None]*v[:,None,:]-v[:,:,None]*u[:,None,:],p)
def vector(L,R,a,b,p):
    B=blocks([np.vstack((l,r[a],r[b])) for l,r in zip(L,R)],p)
    v=[z[:,C.u6[0],C.u6[1]] for z in B];H=[(z@C.hp.reshape(15,-1)%p).reshape(6,15,15) for z in v]
    vh=conv(v,H,mm,p);t=conv(vh,[z.T for z in v],mm,p)
    JJ=np.zeros((6,6),dtype=np.int64);JJ[:4,:4]=K.J4
    z2=conv([z[:,None]@JJ for z in B],[z[None,:] for z in B],mm,p)
    v2=[(z+z.swapaxes(0,1))[:,:,C.u6[0],C.u6[1]].reshape(36,15)%p for z in z2]
    z3=conv([z[:,:,None]@JJ for z in z2],[z[None,None,:] for z in B],mm,p)
    v3=[(z+z.transpose(2,1,0,3,4))[:,:,:,C.u6[0],C.u6[1]].reshape(216,15)%p for z in z3]
    c=conv(vh,[z.T for z in v2],mm,p);dd=conv(vh,[z.T for z in v3],mm,p)
    e=conv(conv(v2,H,mm,p),[z.T for z in v2],mm,p)
    return {k:[w.reshape(-1) for w in arr] for k,arr in zip('TCDE',(t,c,dd,e))}
Hp=np.zeros((5,10,10),dtype=np.int64);P5=list(combinations(range(5),2))
for i,(a,b) in enumerate(P5):
    for j,(c,d) in enumerate(P5):
        if len({a,b,c,d})==4:
            e=next(iter(set(range(5))-{a,b,c,d}));Hp[e,i,j]=parity((a,b,c,d,e))
def spinquadratics(L,R,x,keys,p):
    B=blocks([np.vstack((l,x@r%p)) for l,r in zip(L,R)],p);ind=np.array(P5).T;v=[b[:,ind[0],ind[1]] for b in B]
    u=conv([z@Hp for z in v],[z.T for z in v],mm,p);u=[z.transpose(1,2,0) for z in u]
    J=np.zeros((5,5),dtype=np.int64);J[:4,:4]=K.J4
    z2=conv([z[:,None]@J for z in B],[z[None,:] for z in B],mm,p);z2=[(z+z.swapaxes(0,1))%p for z in z2]
    res={}
    for k,tag in keys:
        ind=C.O.P[:,tag].T;v0=[z[ind[0],ind[1]] for z in u];v1=[z[ind[-2],ind[-1]] for z in u]
        mid=[z[ind[2]] for z in B] if k=='Y' else [z[ind[2],ind[3]] for z in z2]
        vm=conv(v0,mid,lambda a,b:np.einsum('ia,iab->ib',a,b),p)
        res[k,tag]=conv(vm,v1,lambda a,b:(a*b).sum(axis=1),p)
    return res
def allinputs(u,tabs,p,d,t0):
    L,R=jets(u,d,p,t0);Vs=[vector(L,R,a,b,p) for a,b in E.pairs]
    v={k:[np.stack([x[k][j] for x in Vs],axis=1) for j in range(d+1)] for k in Vs[0]}
    raw=[z.copy() for z in v['T']]
    # The vector tables can use raw Pluecker extensions. Strip the trace from T
    # to preserve the earlier elementary tables. Other traces feed lower sectors.
    v['T']=[(z-(z@A.js*pow(2,-1,p)%p)[:,None]*A.js)%p for z in raw]
    B=blocks(L,p);P=[z[:,None]+z[None,:] for z in B]
    pf=lambda a,b:a[:,:,0,1]*b[:,:,2,3]-a[:,:,0,2]*b[:,:,1,3]+a[:,:,0,3]*b[:,:,1,2]
    ss=conv(P,P,pf,p);ss=[s.reshape(-1) for s in ss]
    keys=sorted({(k,s) for _,t in tabs[1] for k,s in t if k in ('Y','Z')})
    eye=np.eye(4,dtype=np.int64)
    qs=[spinquadratics(L,R,x,keys,p) for x in list(eye)+[eye[i]+eye[j] for i,j in E.pairs]]
    quad={k:[] for k in keys}
    for k in keys:
        for j in range(d+1):
            coeff=[qs[i][k][j] for i in range(4)]+[(qs[4+h][k][j]-qs[a][k][j]-qs[b][k][j])%p for h,(a,b) in enumerate(E.pairs)]
            quad[k].append(np.stack(coeff))
    return v,raw,ss,quad
def calc(tabs,op,u,p,d,t0=0):
    v,raw,s,quad=allinputs(u,tabs,p,d,t0);out=np.zeros((d+1,177,140),dtype=np.int64);rr=cc=0
    for b,sector in enumerate(tabs):
        q=op[f'q{b}'];n=len(q);sp=b in (1,3)
        if sp:
            q=q if b==1 else q@K.JR%p
            ch=np.array([C.skew_chis(x,p) for x in q]);uq,vq=ch[:,0],ch[:,1]
            qc=np.stack([q[:,a]**2%p for a in range(4)]+[q[:,a]*q[:,h]%p for a,h in E.pairs],axis=1)
        if b==2:tr=q@A.js%p
        @cache
        def feature(k,tag):
            ids=C.pm(tag)
            if k=='s':return [z[ids][None,:] for z in s]
            if k in ('Y','Z'):return [qc@z%p for z in quad[k,tag]]
            vals=[z[ids].T for z in v[k]]
            if sp:return ([uq@z%p for z in vals],[vq@z%p for z in vals])
            return [q@z%p for z in vals]
        for i,tab in sector:
            z=[1]+[0]*d;vs=[]
            for k,tag in tab:
                feat=feature(k,tag)
                if sp and k in 'TCDE':vs.append(feat)
                else:z=conv(z,feat,times,p)
            for left,right in zip(vs[::2],vs[1::2]):
                f=conv(left[0],right[1],times,p);g=conv(left[1],right[0],times,p)
                z=conv(z,[(a-b0)%p for a,b0 in zip(f,g)],times,p)
            for j,vec in enumerate(z):
                w=vec.sum(axis=1)%p
                if b==2:w=w*A.powarr(tr,4-i,p)%p
                out[j,rr:rr+n,cc]=w
            cc+=1
        feature.cache_clear();rr+=n
    assert (rr,cc)==(177,139)
    q=op['q2'];small=[z.reshape(6,6) for z in s]
    for a in tri[:10]:
        c=tuple(sorted(set(range(6))-set(a)));sets=[[[int(z[e]) for z in small] for e in combinations(h,2)] for h in (a,c)]
        mass=list(map(sum,zip(*sets[0])));assert mass[0]%p and not any((x-y)%p for x,y in zip(mass,map(sum,zip(*sets[1]))))
        inv=[pow(mass[0]%p,-1,p)]
        for j in range(1,d+1):inv.append(-inv[0]*sum(mass[k]*inv[j-k] for k in range(1,j+1))%p)
        source=[0]*(d+1)
        for x,y,z in sets:
            pp=conv(conv(x,y,times,p),z,times,p)
            h=conv(mass,list(map(sum,zip(conv(x,y,times,p),conv(y,z,times,p),conv(z,x,times,p)))),times,p)
            source=[(k+2*m-n)%p for k,m,n in zip(source,pp,h)]
        for side in (a,c):
            k=36*side[0]+6*side[1]+side[2];f=[q@z[k]%p for z in raw]
            # The two sewn polynomials agree on their cut. An unordered partition
            # needs the average of both off-cut choices before adding Bose contacts.
            src=[x*pow(2,-1,p)%p for x in conv(source,inv,times,p)]
            for _ in range(4):src=conv(src,f,times,p)
            for j in range(d+1):out[j,36:141,-1]=(out[j,36:141,-1]-src[j])%p
    return out
def main(p,d,count,start):
    tabs=tables();op=np.load(root/f'five-angular-fibre-{p}.npz');allm=[];seeds=[];steps=[]
    for seed in range(start,start+180):
        try:w=calc(tabs,op,K.init(seed,p),p,d)
        except (AssertionError,ValueError,StopIteration):continue
        allm.append([op[f'D{j}']@w[j]%p for j in range(d+1)]);seeds.append(seed)
        if len(seeds) in (1,3,6,10,count):
            ranks=[]
            for j in range(d+1):
                mat=np.vstack([x for a in allm for x in a[:j+1]]);_,piv,rows=M.rr(mat,p);ranks.append([len(piv),139 in piv])
            steps.append(dict(frames=len(seeds),ranks=ranks));print('complete five-plane',len(seeds),ranks,flush=True)
        if len(seeds)>=count:break
    if not seeds:raise RuntimeError('no applicable frames')
    mat=np.vstack([x for a in allm for x in a]);rs,piv,rows=M.rr(mat,p)
    (root/f'five-complete-jets-{p}-{d}-{start}.json').write_text(json.dumps(dict(prime=p,degree=d,seeds=seeds,steps=steps,pivots=piv,rows=rows),indent=1))
    np.save(root/f'five-complete-matrix-{p}-{d}-{start}.npy',mat)
if __name__=='__main__':main(*map(int,sys.argv[1:5]))
