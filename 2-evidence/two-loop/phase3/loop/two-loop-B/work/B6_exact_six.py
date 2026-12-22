"""Integer six-wave tensors and exact stationary polarization, through all jet orders."""
from B6_fulltensor import model,plan,perms,AB,pa,pb,off,pair,four,mats,V,defaultdict,Counter
import B6_exact_ops as X
import B6_ratjet as J
from A0010_sew import F as Rat,Path,json,np
from functools import cache
from math import lcm,factorial,prod
from itertools import combinations,combinations_with_replacement,product
from B6_allsextic import canon
from A0010_modcut import mass
def features(L,R):
    # After clearing each frame, T,C,D,E have common residual degree two.
    LL,dl=X.pack(L);rr,dr=X.pack(R)
    _,ids=model();groups={k:[n for t,n in ids if k==t] for k in 'TCDE'}
    pp={k:np.array(v,dtype=np.int64) for k,v in groups.items()}
    ma=[mass(L[:,2*i:2*i+2],L[:,2*j:2*j+2]) for i in range(6) for j in range(6)]
    sm=np.array([J.const(v).v for v in ma],dtype=object).T*dl**4
    assert all(int(v)==v for v in sm.flat);sm=np.array([int(v) for v in sm.flat],dtype=object).reshape(sm.shape)
    jj=np.zeros((6,6),int);jj[:4,:4]=V.J.K.J4
    I=V.C.u6;arr={k:[] for k in pp}
    for ab in AB:
        Z=np.concatenate((LL,rr[:,list(ab)]),axis=1)
        x=Z[:,:,::2].transpose(0,2,1);y=Z[:,:,1::2].transpose(0,2,1)
        B=X.mul(x[:,:,:,None],y[:,:,None,:])-X.mul(y[:,:,:,None],x[:,:,None,:])
        a=B[:,:,I[0],I[1]]
        H=(a@V.C.hp.reshape(15,-1)).reshape(J.N,6,15,15)
        vh=X.batched(a[:,None],H).reshape(J.N,36,15)
        z=X.batched((B@jj)[:,:,None],B[:,None,:])
        v2=(z+z.swapaxes(1,2))[:,:,:,I[0],I[1]].reshape(J.N,36,15)
        zz=X.batched((z@jj)[:,:,:,None],B[:,None,None,:])
        v3=(zz+zz.transpose(0,3,2,1,4,5))[:,:,:,:,I[0],I[1]].reshape(J.N,216,15)
        for k,w in [('T',a),('C',v2),('D',v3)]:
            aa=X.mm(vh,w.transpose(0,2,1)).reshape(J.N,-1)
            arr[k].append(aa[:,pp[k]])
        ee=X.batched(X.batched(v2[:,None],H),v2[:,None].transpose(0,1,3,2)).reshape(J.N,-1)
        arr['E'].append(ee[:,pp['E']])
    a={k:2*np.stack(v,axis=-1) for k,v in arr.items()};js=np.array(V.js,dtype=object)
    a['T']=a['T']-((a['T']@js)//2)[:,:,None]*js
    ix={v:i for i,v in enumerate(ids)};v=np.zeros((J.N,len(ids)+1,6),dtype=object)
    for k,arr in a.items():v[:,[ix[k,i] for i in groups[k]]]=arr
    v[0,-1]=2*dr**2*js
    return sm,v,dl,dr
@cache
def columns():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(v) for v in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    return ker
@cache
def exactmodel():
    ker=columns()
    den=[2*lcm(*(v.denominator for v in r)) for r in ker];ii={v:i for i,v in enumerate(model()[1])};tau=len(ii)
    tabs=V.J.tables();starts=np.cumsum([0]+list(map(len,tabs))).tolist();raw=defaultdict(dict)
    for b in range(3):
        for i,(deg,tab) in enumerate(tabs[b]):
            co=np.array([int(dn*(u[starts[b]+i]+u[starts[4-b]+i])/2) for u,dn in zip(ker,den)],np.int64)
            if not np.any(co):continue
            seq=[(k,perms(k,tuple(tag))) for k,tag in tab]
            for h in range(720):
                s=tuple(sorted(v[h] for k,v in seq if k=='s'));vs=[ii[k,v[h]] for k,v in seq if k!='s'];sign=1
                if b==1:
                    pairs=[]
                    for x,y in zip(vs[::2],vs[1::2]):
                        if x==y:sign=0;break
                        if x>y:sign=-sign
                        pairs.append(tuple(sorted((x,y))))
                    if not sign:continue
                    key=(s,*sorted(pairs))
                elif not deg:key=(s,(),())
                else:
                    vv=sorted(vs)+[tau]*(4-deg);key=(s,tuple(vv[:2]),tuple(vv[2:]))
                dic=raw[b,deg]
                if key in dic:dic[key]+=co*sign
                else:dic[key]=co*sign
    return den,{bd:[(ss,u,v,c) for (ss,u,v),c in xs.items() if np.any(c)] for bd,xs in raw.items()}
@cache
def polar():
    # Six residual bivector coordinates have Klein equation and its harmonic projector.
    kle={(0,5):1,(1,4):-1,(2,3):1}
    def times(a,b):
        v=Counter()
        for k,z in a.items():
            for u,w in b.items():v[tuple(sorted(k+u))]+=z*w
        return v
    def lap(a):
        v=Counter()
        for k,z in a.items():
            for (i,j),sg in kle.items():
                if i not in k or j not in k:continue
                q=list(k);q.remove(i);q.remove(j);v[tuple(q)]+=sg*k.count(i)*k.count(j)*z
        return v
    st=[]
    for ab in AB:
        v=15;s=1
        for i in ab:
            j=(i+2)%4;s*=(-1)**((v%(1<<j)).bit_count())*(1 if i<2 else -1);v^=1<<j
        st.append((AB.index(tuple(i for i in range(4) if v>>i&1)),s))
    ham=np.zeros((126,126),dtype=object)
    for i,k in enumerate(four):
        a={k:40};d=lap({k:1})
        for e,w in times(d,kle).items():a[e]=a.get(e,0)-8*w
        for e,w in times(times(lap(d),kle),kle).items():a[e]=a.get(e,0)+w
        for e,w in a.items():
            p=[st[j] for j in e];seq=tuple(sorted(j for j,s in p))
            ham[i,four.index(e)]+=w;ham[i,four.index(seq)]+=prod(s for j,s in p)*w
    def ww(n):
        ps=list(combinations_with_replacement(range(n),2));fs=list(combinations_with_replacement(range(n),4))
        mat=np.zeros((len(fs),len(ps)**2),dtype=object)
        for i,a in enumerate(ps):
            for j,b in enumerate(ps):
                e=tuple(sorted(a+b));fac=prod(factorial(e.count(v)) for v in set(e))
                mat[fs.index(e),i*len(ps)+j]=fac*(1+int(a[0]!=a[1]))*(1+int(b[0]!=b[1]))
        return mat
    return ham@ww(6),ww(4)
def oddform():
    M=V.C.ext[:,None]@V.J.K.JR@V.C.ext[None,:];M=M-M.transpose(1,0,2,3)
    p4=list(combinations_with_replacement(range(4),2));ext=list(combinations(range(6),2))
    return np.array(ext).T,np.array([[int(M[a,b,i,j]+int(i!=j)*M[a,b,j,i]) for i,j in p4] for a,b in ext],dtype=object)
def chart(c):
    return np.array([int(v) for v in c],dtype=object)
def tensor(sm,feat,dl,dr):
    den,rows=exactmodel();p4=list(combinations_with_replacement(range(4),2));q4=list(combinations_with_replacement(range(4),4))
    mat1=np.array([[q4.index(tuple(sorted(x+y))) for y in p4] for x in p4])
    out0=np.zeros((J.N,len(den),1),dtype=object);mid=np.zeros((J.N,len(den),126),dtype=object);odd=np.zeros((J.N,len(den),35),dtype=object)
    def mk_mono(k):
        if not k:return J.unit
        if len(k)==1:return sm[:,k[0]]
        n=len(k)//2;return X.mul(mono(k[:n]),mono(k[n:]))
    mono=cache(mk_mono)
    (aa,bb),od=oddform()
    @cache
    def pr(b,k):
        x=feat[:,k[0]];y=feat[:,k[1]]
        if b==2:return X.mul(x[:,pa],y[:,pb])+X.mul(x[:,pb],y[:,pa])*off
        return (X.mul(x[:,aa],y[:,bb])-X.mul(x[:,bb],y[:,aa]))@od
    m0=Counter()
    for tup in product(range(6),repeat=4):
        z=prod(V.js[j] for j in tup)
        if z:m0[tuple(sorted(tup))]+=z
    m0=np.array([m0[k]*16*dr**8 for k in four],dtype=object)
    for (b,d),tab in rows.items():
        # A zero in the truncated integer ring is certified exactly.
        active=[(s,u,v,c) for s,u,v,c in tab if np.any(mono(s))]
        if not active:continue
        if not d:
            vals=np.stack([mono(s) for s,u,v,c in active],axis=1)@np.array([chart(c) for s,u,v,c in active],dtype=object)
            if b==0:out0[:,:,0]=-vals
            else:mid+=vals[:,:,None]*m0
            continue
        # Attach masses to left or right, then sort by their nonzero supports.
        atoms=defaultdict(list)
        for s,u,v,c in active:atoms[s,u].append((v,c))
        for (s,u),edges in atoms.items():
            left=pr(b,u);left=X.mul(left,mono(s)) if s else left
            if not np.any(left):continue
            # Summing the right side first cuts out large whole blocks before
            # the bilinear jet product is taken.
            deps=[(pr(b,v),c) for v,c in edges if np.any(pr(b,v))]
            if not deps:continue
            e=left.shape[1];cols=np.array([co for v,co in deps],dtype=object)
            right=(np.stack([v for v,c in deps],axis=-1)@cols).transpose(0,2,1)
            lut=mats if b==2 else mat1;dst=mid if b==2 else odd
            for j in range(e):
                G=X.mul(left[:,j],right)
                # For fixed first pair, the unordered second pair gives
                # distinct four-monomials and needs no repeated-index reduction.
                dst[:,:,lut[j]]+=G
    m4,w1=polar()
    return [out0,-X.prodconst(odd,w1),-X.prodconst(mid,m4)],[np.array(den,dtype=object)*dl**24,np.array(den,dtype=object)*dl**24*dr**8*16*24,np.array(den,dtype=object)*dl**24*dr**8*16*80*24]
def evaluate(L,R):return tensor(*features(L,R))



