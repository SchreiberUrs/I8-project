"""Calibrated contraction of projected 3210 probes against the physical
central sextic. Only h0,h1 are used here: each is exactly supported in
this sector. All products are over F_65537 for a lower-image rank bound.
"""
from A0010_modcut import *
from A0010_sew import V
from A0010_six28 import fullcoeff
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path
import json
P=F.P;pair=list(combinations_with_replacement(range(6),2));pa=np.array([a for a,b in pair]);pb=np.array([b for a,b in pair]);off=(pa!=pb).astype(np.int64)
four=list(combinations_with_replacement(range(6),4));mats=np.array([[four.index(tuple(sorted(a+b))) for b in pair] for a in pair])
def batched(x,y):
    # Last two axes are matrix axes. Coefficients and sums fit in int64.
    sh=np.broadcast_shapes(x.shape[1:-2],y.shape[1:-2]);z=np.empty((F.N,*sh,x.shape[-2],y.shape[-1]),dtype=np.int64)
    for n,(ii,jj) in enumerate(F.dots):
        z[n]=np.sum(x[ii]@y[jj],axis=0)%P
    return z
def covariants(L,R,only=None):
    Z=np.stack([F.pack(np.vstack((L,R[list(ab)]))) for ab in AB],axis=1)
    u=Z[:,:,:,::2].transpose(0,1,3,2);v=Z[:,:,:,1::2].transpose(0,1,3,2)
    B=(F.mul(u[:,:,:,:,None],v[:,:,:,None,:])-F.mul(v[:,:,:,:,None],u[:,:,:,None,:]))%P
    I=V.C.u6;h=B[:,:,:,I[0],I[1]];H=(h@V.C.hp.reshape(15,-1)%P).reshape(F.N,6,6,15,15)
    # vh[i,j,:] is the Levi-Civita product of the two external bivectors.
    vh=batched(h[:,:,None,:,:],H).reshape(F.N,6,36,15)
    # Check the pair-label order against the archive (h @ H has j outer).
    form=np.zeros((6,6),dtype=np.int64);form[:4,:4]=V.J.K.J4
    z=batched((B@form%P)[:,:,:,None],B[:,:,None,:])
    v2=((z+z.swapaxes(2,3))%P)[:,:,:,:,I[0],I[1]].reshape(F.N,6,36,15)
    def mm(y):
        return np.stack([F.mm(vh[:,i],y[:,i].transpose(0,2,1)).reshape(F.N,-1) for i in range(6)],axis=2)
    tc=mm(h);cc=mm(v2)
    js=np.array(V.js,dtype=np.int64);tt=(tc-((tc@js)%P)[:,:,None]*js*pow(2,-1,P))%P
    massv=[mass(L[:,2*i:2*i+2],L[:,2*j:2*j+2]) for i in range(6) for j in range(6)]
    return {'T':tt,'C':cc,'s':F.pack(np.array(massv,dtype=object))}
def const_gemm(a,b):
    # Use binary64 as an efficient exact integer accumulator only inside
    # the 53-bit bound. Inputs have been reduced to canonical residues.
    assert a.shape[-1]*(P-1)**2<2**53
    return (a.astype(np.float64)@b.astype(np.float64)).astype(np.int64)%P
@cache
def table():
    out=[]
    for (coeff,d,word) in fullcoeff():
        q=[F.red(x) for x in coeff[1:3]]
        if any(q):out.append((q,d,word))
    return out
def coeffpair(x,y):
    return (F.mul(x[:,:,pa],y[:,:,pb])+F.mul(x[:,:,pb],y[:,:,pa])*off)%P
@cache
def operators():
    from collections import Counter
    Q={(0,5):1,(1,4):-1,(2,3):1};js=V.js
    def times(a,b):
        c=Counter()
        for x,p in a.items():
            for y,q in b.items():c[tuple(sorted(x+y))]+=p*q
        return c
    def lap(a):
        c=Counter()
        for k,p in a.items():
            for (i,j),s in Q.items():
                if i in k and j in k:
                    u=list(k);u.remove(i);u.remove(j);c[tuple(u)]+=p*k.count(i)*k.count(j)*s
        return c
    tau={(i,):x for i,x in enumerate(js) if x};tau2=times(tau,tau);tau4=times(tau2,tau2)
    m2=np.zeros((21,126),dtype=np.int64)
    for i,k in enumerate(pair):
        for ky,v in times({k:1},tau2).items():m2[i,four.index(ky)]=v%P
    m0=np.array([tau4.get(k,0) for k in four],dtype=np.int64)
    # Residual symplectic star acts on each of the four flavours.
    st=[]
    for ab in AB:
        v=15;sg=1
        for i in ab:
            j=(i+2)%4;sg*=(-1)**((v% (1<<j)).bit_count())*(1 if i<2 else -1);v^=1<<j
        st.append((AB.index(tuple(i for i in range(4) if v>>i&1)),sg))
    ham=np.zeros((126,126),dtype=np.int64)
    for i,k in enumerate(four):
        f={k:1};d=lap(f);d2=lap(d);a=Counter(f)
        for e,v in times(d,Q).items():a[e]-=v*pow(5,-1,P)
        for e,v in times(times(d2,Q),Q).items():a[e]+=v*pow(40,-1,P)
        for e,v in a.items():
            sel=[st[j] for j in e];seq=tuple(sorted(j for j,s in sel));sg=np.prod([s for j,s in sel])
            ham[i,four.index(e)]+=v;ham[i,four.index(seq)]+=int(sg)*v
    ham=ham%P*pow(2,-1,P)%P
    w=np.zeros((126,441),dtype=np.int64)
    for i,k in enumerate(pair):
        for j,r in enumerate(pair):
            e=tuple(sorted(k+r));fac=factorial(4)
            for n in set(e):fac//=factorial(e.count(n))
            w[four.index(e),21*i+j]=(1+off[i])*(1+off[j])*pow(fac,-1,P)%P
    return m0,m2,const_gemm(ham,w)
def actual(forms):
    a0=np.zeros((F.N,2),dtype=np.int64);a2=np.zeros((F.N,2,21),dtype=np.int64);a4=np.zeros((F.N,2,126),dtype=np.int64);s=forms['s']
    for q,d,w in table():
        if d==4:
            terms=[forms[k][:,p] for k,p in w]
            x=coeffpair(*terms[:2]);y=coeffpair(*terms[2:]);m=F.mm(x.transpose(0,2,1),y)
            z=np.zeros((F.N,126),dtype=np.int64)
            for i in range(21):np.add.at(z,(slice(None),mats[i]),m[:,i])
            a4=(a4+z[:,None]*np.array(q)[None,:,None])%P
        else:
            weight=None;ls=[]
            for k,pm in w:
                if k=='s':weight=s[:,pm] if weight is None else F.mul(weight,s[:,pm])
                else:ls.append(forms[k][:,pm])
            if d==0:a0=(a0+(weight.sum(axis=1)%P)[:,None]*q)%P
            else:
                x,y=ls;m=F.mm(F.mul(weight[:,:,None],x).transpose(0,2,1),y)
                z=(m[:,pa,pb]+m[:,pb,pa]*off)%P
                a2=(a2+z[:,None]*np.array(q)[None,:,None])%P
    m0,m2,m4=operators()
    cand=(a4+a0[:,:,None]*m0+const_gemm(a2,m2))%P
    return -const_gemm(cand,m4)%P
@cache
def detector(name):
    j=int(name[-1])+3
    z=json.loads((Path(__file__).parent/'A0010-3210-normal.json').read_bytes())['contractions'][name]
    data=[(tuple((k>>(8*f))&255 for f in range(4)),v) for k,v in z]
    words=sorted({x for q,v in data for x in q})
    # Put the single exceptional flavour on the right in every gravitino
    # test (raw b=2 coefficients symmetric across species).
    tup=[]
    for q,v in data:
        q=tuple(sorted(q,key=lambda x:((x>>(2*(j-3)))&3)!=2));tup.append((q,v))
    l=sorted({q[:2] for q,v in tup});r=sorted({q[2:] for q,v in tup})
    li={q:i for i,q in enumerate(l)};ri={q:i for i,q in enumerate(r)}
    K=np.zeros((len(l),len(r)),dtype=np.int64)
    for q,v in tup:K[li[q[:2]],ri[q[2:]]]+=v
    return words,[[[words.index(a),words.index(b)] for a,b in pp] for pp in (l,r)],K%P
def pull(X,pairs,K):
    z=[]
    for pp in pairs:
        u,v=np.array(pp).T;x,y=X[:,u],X[:,v]
        z.append((F.mul(x[:,:,pa],y[:,:,pb])+F.mul(x[:,:,pb],y[:,:,pa]))%P*pow(2,-1,P)%P)
    ll,rr=z;right=const_gemm(K,rr.transpose(1,0,2).reshape(K.shape[1],-1)).reshape(len(ll[0]),F.N,21).transpose(1,0,2)
    return F.mm(ll.transpose(0,2,1),right).reshape(F.N,-1)
def evaluate(name,i,theta,xi,rs,direction=(2,3,-1,4)):
    j=int(name[-1])+3;spin=3 if name.startswith('psi') else 4
    L,R,row,pre,s=frame(j,i,spin,theta,xi,rs,direction)
    words,pp,K=detector(name);X=minors(j,i,row,s,words)
    W=pull(X,pp,K);H=actual(covariants(L,R))
    val=F.mul(F.mul(H,W[:,None,:]).sum(axis=-1)%P,pre.v if isinstance(pre,F.Q) else F.const(pre).v)
    return (val[-1]*pow(840,-1,P)%P).tolist()
if __name__=='__main__':
    from time import process_time
    import sys
    name=sys.argv[1] if len(sys.argv)>1 else 'grav1';i=int(sys.argv[2]) if len(sys.argv)>2 else 0
    now=process_time();print(json.dumps(dict(name=name,emitter=i,values=evaluate(name,i,1,[0,2,-1,3],[(1,3),(2,-3),(3,1),(-1,2)]),cpu=round(process_time()-now,2))))

