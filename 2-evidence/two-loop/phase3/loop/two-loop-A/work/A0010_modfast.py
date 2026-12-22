"""Group the two actual central sextic Bose sums before taking Taylor
products. All five-dimensional identities used here are inside-block
symmetries; no four-plane specialization enters this optimization."""
from A0010_modstate import *
from collections import Counter,defaultdict
def nrm(k,id):
    if k=='s':
        a,b=divmod(id,6);return 6*min(a,b)+max(a,b)
    if k=='T':
        a,r=divmod(id,36);b,c=divmod(r,6);z=sorted((a,b,c))
        return 36*z[0]+6*z[1]+z[2]
    a,r=divmod(id,216);b,r=divmod(r,36);c,d=divmod(r,6)
    return 216*min(a,b)+36*max(a,b)+6*min(c,d)+max(c,d)
@cache
def structure():
    source=defaultdict(lambda:[Counter(),Counter()])
    for q,deg,word in table():
        for f in range(720):
            s=tuple(sorted(nrm(k,int(p[f])) for k,p in word if k=='s'))
            v=tuple(sorted(nrm(k,int(p[f])) for k,p in word if k!='s'));k=next((k for k,p in word if k!='s'),'s')
            for a,n in enumerate(q):
                if n:source[k,deg,a][0][s,v]+=n
    xs={k:[(s,v,z%P) for (s,v),z in r[0].items() if z%P] for k,r in source.items()}
    ids={k:sorted({i for (key,d,a),ts in xs.items() if key==k for s,v,z in ts for i in v}) for k in ('T','C')}
    mono={s for ts in xs.values() for s,v,z in ts};layers={}
    def add(s):
        if s in layers.setdefault(len(s),set()):return
        layers[len(s)].add(s)
        if len(s)>1:add(s[:len(s)//2]);add(s[len(s)//2:])
    for s in mono:add(s)
    levels={k:sorted(v) for k,v in layers.items()}
    root={k:{v:i for i,v in enumerate(vs)} for k,vs in levels.items()}
    edges={}
    for d,vs in levels.items():
        if d<2:continue
        m=d//2
        edges[d]=([root[m][v[:m]] for v in vs],[root[d-m][v[m:]] for v in vs])
    ds={};C4={}
    for (k,d,z),ts in xs.items():
        if d==4:
            pp=[(v[:2],v[2:],c) for s,v,c in ts];left=sorted({a for a,b,c in pp});right=sorted({b for a,b,c in pp})
            mat=np.zeros((len(left),len(right)),dtype=np.int64);li={q:i for i,q in enumerate(left)};ri={q:i for i,q in enumerate(right)}
            for a,b,c in pp:mat[li[a],ri[b]]+=c
            C4[z]=(left,right,mat%P);continue
        nv=len(ids[k]) if d else 1;loc={v:i for i,v in enumerate(ids[k])} if d else {}
        pos=[];w=[];sg=[]
        for s,v,c in ts:
            pos.append(nv*loc[v[0]]+loc[v[1]] if d else 0);w.append(root[len(s)][s]);sg.append(c)
        perm=np.argsort(pos);pos=np.array(pos)[perm];un,ix=np.unique(pos,return_index=True)
        ds[k,d,z]=(len(s),nv,un,ix,np.array(w)[perm],np.array(sg)[perm])
    pairs=sorted(set(q for l,r,K in C4.values() for pp in (l,r) for q in pp));pi={q:i for i,q in enumerate(pairs)}
    C4={k:(np.array([pi[q] for q in l]),np.array([pi[q] for q in r]),m) for k,(l,r,m) in C4.items()}
    return levels,edges,ids,ds,np.array(pairs),C4
def fast(forms):
    lev,ed,ids,tabs,ps,T=structure();S=forms['s'];mono={1:S[:,[o[0] for o in lev[1]]]}
    for n in sorted(ed):
        u,v=ed[n];mono[n]=F.mul(mono[n//2][:,u],mono[n-n//2][:,v])
    a0=np.zeros((F.N,2),dtype=np.int64);a2=np.zeros((F.N,2,21),dtype=np.int64);a4=np.zeros((F.N,2,126),dtype=np.int64)
    for (k,d,b),(l,nv,un,ix,w,sg) in tabs.items():
        val=np.add.reduceat(mono[l][:,w]*sg,ix,axis=1)%P
        if not d:a0[:,b]=val[:,0];continue
        W=np.zeros((F.N,nv*nv),dtype=np.int64);W[:,un]=val;W=W.reshape(F.N,nv,nv)
        v=forms[k][:,ids[k]]
        g=F.mm(v.transpose(0,2,1),F.mm(W,v))
        a2[:,b]=(a2[:,b]+g[:,pa,pb]+g[:,pb,pa]*off)%P
    # Sparse pair axis; split large coefficient products to control memory.
    C=forms['C'];cr=np.concatenate([coeffpair(C[:,pp[:,0]],C[:,pp[:,1]]) for pp in np.array_split(ps,max(1,(len(ps)+23)//24))],axis=1)
    for a,(l,r,m) in T.items():
        u=cr[:,l];v=cr[:,r];kv=const_gemm(m,v.transpose(1,0,2).reshape(len(r),-1)).reshape(len(l),F.N,21).transpose(1,0,2)
        p=F.mm(u.transpose(0,2,1),kv)
        for i in range(21):np.add.at(a4[:,a],(slice(None),mats[i]),p[:,i])
    m0,m2,m4=operators();c=(a4+a0[:,:,None]*m0+const_gemm(a2,m2))%P
    return -const_gemm(c,m4)%P
if __name__=='__main__':
    from time import process_time
    t=process_time();z=structure();print('C pairs',len(z[-2]),'weights',{k:len(x) for k,x in z[0].items()},flush=True)
    L,R,row,pre,s=frame(4,0,3,2,[0,2,-1,3],[(1,3),(2,-3),(3,1),(-1,2)]);v=covariants(L,R)
    a=fast(v);old=actual(v);assert np.array_equal(a,old)
    print('full rectangular-jet equality',a.shape,'cpu',round(process_time()-t,2),flush=True)
