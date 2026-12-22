"""Construct T,C,D,E from ordered six-column determinants and original
spinor pairings. This independent form uses only the two spin columns of
each massless wave and never constructs the 6x6 three-bivector chains."""
from A0010_modstate import *
from itertools import product

@cache
def exterior_tab(n,k):
    last={x:i for i,x in enumerate(combinations(range(n),k-1))}
    slots=list(combinations(range(n),k))
    return tuple((np.array([last[q[:h]+q[h+1:]] for q in slots]),np.array([q[h] for q in slots]),(-1)**(k-1-h)) for h in range(k))
def exterior(rows):
    # rows is (jets, batch, nrows, ncols)
    _,batch,k,n=rows.shape
    a=rows[:,:,0]
    for t in range(2,k+1):
        v=0
        for prev,col,sign in exterior_tab(n,t):
            v=v+sign*F.mul(a[:,:,prev],rows[:,:,t-1,col])
        a=v%P
    return a
@cache
def fusion_table():
    cs=list(combinations(range(12),6));i4={t:i for i,t in enumerate(combinations(range(12),4))}
    i2={t:i for i,t in enumerate(combinations(range(12),2))};tables=[]
    for I in AB6:
        comp=tuple(k for k in range(6) if k not in I)
        sgn=(-1)**(sum(I)-1)
        tables.append((np.array([i4[tuple(S[i] for i in comp)] for S in cs]),
                       np.array([i2[tuple(S[i] for i in I)] for S in cs]),sgn))
    return tables
AB6=list(combinations(range(6),2))
def volume(L,R):
    l=F.pack(L);r=F.pack(R)
    lp=exterior(l[:,None])[:,0];rp=exterior(r[:,np.array(AB),:])
    Z=0
    for x,y,sg in fusion_table():Z=Z+sg*F.mul(lp[:,x,None],rp[:,:,y].transpose(0,2,1))
    return Z%P,F.mm((l.transpose(0,2,1)@V.J.K.J4)%P,l)
@cache
def chunks(k,ids):
    # Return six-minor and symplectic-edge indices for each ordered term.
    idx={c:n for n,c in enumerate(combinations(range(12),6))}
    tab=[]
    for code in ids:
        n={'T':3,'C':4,'D':5,'E':5}[k];a=[]
        for _ in range(n):a.append(code%6);code//=6
        a=a[::-1]
        chains={'T':[(0,),(1,),(2,)],'C':[(0,),(1,),(2,3)],
                'D':[(0,),(1,),(2,3,4)],'E':[(0,),(1,2),(3,4)]}[k]
        args=[]
        for chain in chains:
            if len(chain)==1:
                j=a[chain[0]];args.append([((2*j,2*j+1),(),1)]);continue
            ts=[]
            for bs in product((0,1),repeat=len(chain)):
                src=[2*a[g]+d for g,d in zip(chain,bs)]
                tgt=[2*a[g]+1-d for g,d in zip(chain,bs)]
                ed=tuple(12*x+y for x,y in zip(tgt[:-1],src[1:]))
                ts.append(((src[0],tgt[-1]),ed,(-1)**sum(bs)))
            args.append(ts)
        records=[]
        for chosen in product(*args):
            m=sum((p for p,_,_ in chosen),());es=sum((p for _,p,_ in chosen),())
            if len(set(m))<6:continue
            sign=(-1)**sum(x>y for h,x in enumerate(m) for y in m[h+1:])
            records.append((idx[tuple(sorted(m))],es,sign*int(np.prod([s for _,_,s in chosen]))))
        tab.append(records)
    out=[]
    for h in range(max(map(len,tab),default=0)):
        sels=[(n,ls[h]) for n,ls in enumerate(tab) if len(ls)>h]
        dest=np.array([n for n,z in sels]);mi=np.array([m for n,(m,e,s) in sels])
        ed=np.array([e for n,(m,e,s) in sels],dtype=int).T
        sg=np.array([s for n,(m,e,s) in sels]);out.append((dest,mi,ed,sg))
    return out
def cov(k,ids,minor,omega):
    ids=tuple(map(int,ids));out=np.zeros((F.N,len(ids),6),dtype=np.int64);om=omega.reshape(F.N,144)
    for dest,mi,ed,sg in chunks(k,ids):
        w=None
        for e in ed:w=om[:,e] if w is None else F.mul(w,om[:,e])
        q=minor[:,mi]
        if w is not None:q=F.mul(q,w[:,:,None])
        out[:,dest]=(out[:,dest]+q*sg[None,:,None])%P
    return out
def check():
    from A0010_sew import M
    F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t);L,R=G[:4],G[4:]
    li,dl=V.integers(L);rr,dr=V.integers(R);vs=[V.vectors(li,rr,p) for p in AB]
    minor,omega=volume(L,R);rng=np.random.default_rng(3921);ret={}
    for k,length,weight in zip('TCDE',[3,4,5,5],[4,6,8,8]):
        ids=np.unique(rng.integers(0,6**length,400))
        z=cov(k,ids,minor,omega)[0]
        expect=np.stack([[(int(x[k][i])%P)*pow(dl**weight*dr**2,-1,P)%P for x in vs] for i in ids])
        assert np.array_equal(z,expect),(k,np.where(z!=expect),z[:3],expect[:3])
        ret[k]=[int(z.size),int(np.count_nonzero(z))]
    return ret
if __name__=='__main__':print(json.dumps(check()))

