"""Batched integer contraction of the sparse nine-column Bose incidence table."""
from B6_Q_project import S,J,X,np,fmpq,scaleframe,product,prod,cache,V,pa,pb,off,mats,Counter,combinations_with_replacement
from B6_Q_pole import smul
from flint import fmpz_mat
from time import perf_counter
from B6_orbit_native import Array, atom_accumulate, matrix_accumulate, edge_accumulate

def project(L,R,tests):
    st=perf_counter();L,R,scale=scaleframe(L,R);sm,feat,dl,dr=S.features(L,R);den,tables=S.exactmodel();nc=len(den)
    m4,w1=S.polar();ps=list(combinations_with_replacement(range(4),2));fs=list(combinations_with_replacement(range(4),4))
    odd=np.array([[fs.index(tuple(sorted(x+y))) for y in ps] for x in ps]);(aa,bb),of=S.oddform()
    ex=np.array(J.coords,dtype=np.int64);LK={q:i for i,q in enumerate(J.coords)}
    dirs=np.array(list(product((0,1),repeat=4))[1:],dtype=np.int64);deg=ex@dirs.T;inf=np.full(15,1000,np.int64)
    def valuation(s):return deg[s].min(axis=0) if np.any(s) else inf
    @cache
    def mono(p):
        if not p:return J.unit
        if len(p)==1:return sm[:,p[0]]
        n=len(p)//2;return smul(mono(p[:n]),mono(p[n:]))
    flip=Counter()
    for q in product(range(6),repeat=4):
        w=prod(V.js[i] for i in q)
        if w:flip[tuple(sorted(q))]+=w
    trace=np.array([flip[q]*16*dr**8 for q in S.four],dtype=object);scalejet=np.array([scale**sum(q) for q in J.coords],dtype=object)
    raw=np.zeros((len(tests),3,nc),dtype=object);U={};vec={};klist=[]
    for j,(k,ws,ds) in enumerate(tests):
        klist.append(LK[k])
        for b,w in enumerate(ws):
            if w is None or not np.any(w):continue
            a=w*scalejet[:,None]
            if b==0:vec[j,b]=a[:,0]
            elif b==1:U[j,b]=X.prodconst(a,w1.T)[:,odd]
            else:
                a=X.prodconst(a,m4.T);U[j,b]=a[:,mats];vec[j,b]=a@trace
    for (b,d),rows in tables.items():
        if d:continue
        for j,k in enumerate(klist):
            if (j,b) not in vec:continue
            v=vec[j,b];mom=[(i,h) for i,h in J.dots[k] if v[h]]
            if not mom:continue
            for mass,p,q,c in rows:
                m=mono(mass);z=sum(m[i]*v[h] for i,h in mom if m[i])
                if z:raw[j,b]+=z*c.astype(object)
    present=np.any(feat!=0,axis=2).T.copy();fv=np.array([valuation(z) for z in present])
    features=Array.pack(feat);tmp=Array((1,))
    for b in (1,2):
        rows=[r for (q,d),tab in tables.items() if q==b and d for r in tab]
        if not any((j,b) in U for j in range(len(tests))):continue
        polys=sorted({r[0] for r in rows});pid={s:i for i,s in enumerate(polys)}
        mass=np.stack([mono(s) for s in polys]);mh=mass!=0;mv=np.array([valuation(x) for x in mh])
        pp=sorted({p for s,u,v,c in rows for p in (u,v)});pi={p:i for i,p in enumerate(pp)};p0,p1=np.array(pp).T
        av=fv[p0]+fv[p1]
        im,iu,iv=np.array([(pid[s],pi[u],pi[v]) for s,u,v,c in rows]).T
        cf=np.stack([c for s,u,v,c in rows]).astype(object)
        jj={};pcap=np.full((len(pp),15),-1000,np.int64);start=perf_counter()
        for j,k in enumerate(klist):
            if (j,b) not in U:continue
            F=U[j,b];fhas=np.any(F!=0,axis=(1,2));uf=valuation(fhas);room=deg[k]-uf
            good=np.all(mv[im]+av[iu]+av[iv]<=room,axis=1)
            if not np.any(good):continue
            ids=np.flatnonzero(good);jj[j]=(ids,fhas,uf)
            np.maximum.at(pcap,iu[ids],room-mv[im[ids]]-av[iv[ids]])
            np.maximum.at(pcap,iv[ids],room-mv[im[ids]]-av[iu[ids]])
        if not jj:continue
        dim=10 if b==1 else 21
        atom=[];index=[];n0=len(pp)
        mass_native=Array.pack(mass.T)
        for t,D in enumerate(deg):
            ix=np.flatnonzero(np.all((D>=av)&(D<=pcap),axis=1))
            z=Array((len(ix),dim))
            if len(ix):
                left,right=p0[ix],p1[ix]
                for i,h in J.dots[t]:
                    keep=np.flatnonzero(present[left,i]&present[right,h])
                    if len(keep):atom_accumulate(b,features,i,h,z,left[keep],right[keep],keep)
                live=np.flatnonzero(np.any(z.words()!=0,axis=1))
            else:live=np.array([],dtype=int)
            lookup=np.full(n0,-1,np.int32)
            lookup[ix[live]]=live
            atom.append(z);index.append(lookup)
        for j,(ids,fhas,uf) in jj.items():
            k=klist[j];F=U[j,b];im0,iu0,iv0=im[ids],iu[ids],iv[ids];cc=cf[ids]
            edge=Array((len(ids),));Fn=Array.pack(F)
            for x,h in J.dots[k]:
                blocks=[];needed=np.zeros(n0,bool);okx=np.all(av[iu0]+uf<=deg[x],axis=1)
                for y,e in J.dots[h]:
                    rhs=index[y][iv0]
                    live=np.flatnonzero((rhs>=0)&mh[im0,e]&okx)
                    if len(live):blocks.append((y,e,live,rhs[live]));needed[iu0[live]]=True
                use=np.flatnonzero(needed)
                if not len(use):continue
                rmap=np.full(n0,-1,np.int32);rmap[use]=np.arange(len(use));left=Array((len(use),dim))
                for a,t in J.dots[x]:
                    if not fhas[t]:continue
                    nu=index[a][use];nz=np.flatnonzero(nu>=0)
                    if not len(nz):continue
                    matrix_accumulate(atom[a],Fn,t,left,nu[nz],nz)
                actual=np.any(left.words()!=0,axis=1)
                for y,e,live,rhs in blocks:
                    ll=rmap[iu0[live]];nz=np.flatnonzero(actual[ll])
                    if not len(nz):continue
                    who=live[nz]
                    edge_accumulate(left,atom[y],mass_native,edge,ll[nz],rhs[nz],im0[who]+e*len(mass),who,tmp)
            non=np.flatnonzero(edge.words()!=0)
            # The odd native tensor strips the common factor two from each of
            # its two antisymmetric atom tensors. Restore the product here.
            if len(non):raw[j,b]+=(4 if b==1 else 1)*(edge.unpack()[non]@cc[non])
        print('native exact orbit sector',b,len(rows),sum(z.shape[0] for z in atom),round(perf_counter()-start,2),flush=True)
    norm=(dl**24,dl**24*dr**8*16*24,dl**24*dr**8*16*80*24)
    return np.array([[-sum(fmpq(raw[j,b,c],int(den[c])*norm[b]*ds[b]*scale**sum(k)) for b in range(3)) for c in range(nc)] for j,(k,ws,ds) in enumerate(tests)],dtype=object)


