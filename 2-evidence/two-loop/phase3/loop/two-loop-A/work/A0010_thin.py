"""Two independent compatible sextic combinations whose complete five-
dimensional stationary vertices use only s,T,C. Handles every raw Fock
sector with the physical conjugacy normalization. The central sector uses
the primitive harmonic lift and the odd sectors use the symplectic pair.
"""
from A0010_modfast import *
from A0010_sew import F as Rat
from math import prod
mix=[[0,0,0,2,2,6,7,0],[0,0,0,2,-2,0,-1,2]]
P4=list(combinations_with_replacement(range(4),2));I4=np.array(P4)
quad4=list(combinations_with_replacement(range(4),4))
@cache
def thin_tables():
    chi=Path(__file__).resolve().parents[3]/'work/two-loop/chi9-seven'
    ker=[[Rat(a) for a in r] for r in json.loads((chi/'SEXTIC-HOMOGENEOUS-KERNEL.json').read_bytes())['kernel']]
    c=[[sum(a*b for a,b in zip(q,vs)) for vs in zip(*ker)] for q in mix]
    tabs=V.J.tables();starts=np.cumsum([0]+list(map(len,tabs))).tolist();out=[]
    for b in range(3):
        for j,(deg,wt) in enumerate(tabs[b]):
            cf=[F.red((v[starts[b]+j]+v[starts[4-b]+j])/2) for v in c]
            if not any(cf):continue
            assert all(k in 'sTC' for k,_ in wt)
            p=[(k,V.C.pm(w)) for k,w in wt]
            for f in range(720):
                ss=tuple(sorted(nrm(k,int(pm[f])) for k,pm in p if k=='s'))
                vv=[(k,nrm(k,int(pm[f]))) for k,pm in p if k!='s'];sg=1
                if deg==4:
                    pairs=[]
                    for a,g in zip(vv[::2],vv[1::2]):
                        if b==1 and a==g:sg=0;break
                        if b==1 and a>g:sg=-sg
                        pairs.append(tuple(sorted((a,g))))
                    vv=sorted(pairs)
                else:vv=sorted(vv)
                if sg:out.append((b,deg,ss,tuple(vv),tuple((sg*x)%P for x in cf)))
    records=[defaultdict(Counter),defaultdict(Counter)]
    for b,d,ss,vs,cs in out:
        for z,v in enumerate(cs):records[z][b,d][ss,vs]+=v
    return [{bd:{k:v%P for k,v in rec.items() if v%P} for bd,rec in r.items()} for r in records]
@cache
def spec():
    tables=thin_tables();mons={s for r in tables for tab in r.values() for s,v in tab};levels={}
    def add(v):
        a=levels.setdefault(len(v),set())
        if v in a:return
        a.add(v)
        if len(v)>1:add(v[:len(v)//2]);add(v[len(v)//2:])
    for v in mons:add(v)
    mm={n:{a:i for i,a in enumerate(sorted(v))} for n,v in levels.items()};ops={};configs=[];types={}
    for n,tab in mm.items():
        if n>=2:
            m=n//2;ops[n]=([mm[m][v[:m]] for v in tab],[mm[n-m][v[m:]] for v in tab])
    for a,t in enumerate(tables):
        for (b,d),states in t.items():
            VS=sorted({u for ss,v in states for u in v});ids={u:n for n,u in enumerate(VS)}
            if d:types[b,d]=VS if (b,d) not in types else sorted(set(types[b,d]).union(VS))
    for a,t in enumerate(tables):
        for (b,d),states in t.items():
            if not states:continue
            vs=types.get((b,d),[]);nv=max(1,len(vs));ids={q:i for i,q in enumerate(vs)}
            pos=[];mul=[];sind=[]
            for (ss,v),c in states.items():
                pos.append(nv*ids[v[0]]+ids[v[1]] if v else 0);mul.append(c);sind.append(mm[len(ss)][ss])
            order=np.argsort(pos);uu,ii=np.unique(np.array(pos)[order],return_index=True)
            configs.append((a,b,d,len(ss),nv,uu,ii,np.array(mul)[order],np.array(sind)[order]))
    return [k[0] for k in mm[1]],ops,types,configs
@cache
def odd_basis():
    M=V.C.ext[:,None]@V.J.K.JR@V.C.ext[None,:];M=M-M.transpose(1,0,2,3)
    ext=list(combinations(range(6),2));A=np.array([[M[a,b,i,j]+int(i!=j)*M[a,b,j,i] for i,j in P4] for a,b in ext],dtype=np.int64)
    pairs=np.array(ext)
    return pairs,A%P
@cache
def weight4():
    # Raw b=1 polynomial in four variables, with symmetric polarization.
    out=np.zeros((35,100),dtype=np.int64);sums=np.empty((10,10),dtype=np.int64)
    for i,a in enumerate(P4):
        for j,b in enumerate(P4):
            e=tuple(sorted(a+b));fac=24//prod(factorial(e.count(z)) for z in set(e));k=quad4.index(e)
            sums[i,j]=k
            out[k,10*i+j]=(1+int(a[0]!=a[1]))*(1+int(b[0]!=b[1]))*pow(fac,-1,P)%P
    return sums,out
def make(forms):
    singles,ops,types,configs=spec();mon={0:F.unit[:,None],1:forms['s'][:,singles]}
    for n in sorted(ops):
        u,v=ops[n];m=n//2;mon[n]=F.mul(mon[m][:,u],mon[n-m][:,v])
    base={}
    def collect(vs):return np.stack([forms[k][:,i] for k,i in vs],axis=1)
    for (b,d),vs in types.items():
        if d==2:base[b,d]=collect(vs);continue
        rs=[]
        for part in np.array_split(np.asarray(vs,dtype=object),max(1,(len(vs)+31)//32)):
            u=collect(part[:,0]);v=collect(part[:,1])
            if b==1:
                pairs,A=odd_basis();a,c=pairs.T
                vv=(F.mul(u[:,:,a],v[:,:,c])-F.mul(u[:,:,c],v[:,:,a]))%P
                rs.append(const_gemm(vv,A))
            else:rs.append(coeffpair(u,v))
        base[b,d]=np.concatenate(rs,axis=1)
    out0=np.zeros((F.N,2,1),dtype=np.int64);a0=out0[:,:,0].copy();a2=np.zeros((F.N,2,21),dtype=np.int64)
    a4=np.zeros((F.N,2,126),dtype=np.int64);odd=np.zeros((F.N,2,35),dtype=np.int64);m4,w4=weight4()
    for a,b,d,ln,nv,un,ix,coef,idx in configs:
        val=np.add.reduceat(mon[ln][:,idx]*coef,ix,axis=1)%P
        if not d:
            if b==0:out0[:,a,0]=val[:,0]
            else:a0[:,a]=val[:,0]
            continue
        v=base[b,d];W=np.zeros((F.N,nv*nv),dtype=np.int64);W[:,un]=val;W=W.reshape(F.N,nv,nv)
        g=F.mm(v.transpose(0,2,1),F.mm(W,v))
        if d==2:a2[:,a]=(g[:,pa,pb]+g[:,pb,pa]*off)%P
        else:
            arr=odd[:,a] if b==1 else a4[:,a];m=m4 if b==1 else mats
            for i in range(len(m)):np.add.at(arr,(slice(None),m[i]),g[:,i])
    m0,m2,mc=operators();central=(a4+a0[:,:,None]*m0+const_gemm(a2,m2))%P
    return [-out0%P,-const_gemm(odd%P,w4)%P,-const_gemm(central,mc)%P]
if __name__=='__main__':
    from A0010_sew import M
    F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t);c=covariants(G[:4],G[4:])
    print([v.shape for v in make(c)],flush=True)

