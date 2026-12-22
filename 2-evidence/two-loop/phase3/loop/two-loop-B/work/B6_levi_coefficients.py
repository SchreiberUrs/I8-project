"""Coordinates of the degree-four orbital image in Levi adjoint times ordinary adjoint."""
from B6_levi_cup import W,rep,ordw,diff,np,kw,KA,fmpz_mat,Path,sha256,json
from B5_soft_stabilizer_ce import N,gl
from flint import fmpq_mat
from itertools import combinations,product
from math import lcm,gcd
from functools import reduce

def differential(t,mw,act):
    _,lo=ordw(t,mw);_,hi=ordw(t+1,mw)
    m=sum(map(len,hi.values()));n=sum(map(len,lo.values()))
    a=np.zeros((m,n),np.int64);_,ds=diff(t,mw,act)
    for w,v in ds.items():
        if v.size:a[np.ix_(hi[w],lo[w])]=v
    return a

def span(a):
    ar=fmpq_mat(a.tolist());_,cols=ar.rref();n=ar.ncols()
    # The first nonzero in each nonzero row of RREF identifies an original independent column.
    rr=ar.rref()[0];pick=[next(j for j in range(n) if rr[i,j]) for i in range(cols)]
    return a[:,pick]

def rational_int(q):
    den=lcm(*(int(x.q) for x in q));d=[int(x*den) for x in q]
    g=reduce(gcd,d,0)
    return [x//g for x in d] if g else d

def action(O,t):
    sets=list(combinations(range(6),t));pos={s:i for i,s in enumerate(sets)}
    src=np.column_stack([a.ravel() for a in N]);b=np.column_stack([(O@a-a@O).ravel() for a in N])
    ids=[]
    for j,row in enumerate(src):
        if fmpz_mat(src[ids+[j]].tolist()).rank()>len(ids):ids.append(j)
    tr=fmpq_mat(src[ids].tolist()).solve(fmpq_mat(b[ids].tolist()))
    M=np.array([[int(tr[i,j]) for j in range(6)] for i in range(6)])
    assert np.array_equal(src@M,b)
    out=np.zeros((len(sets),len(sets)),np.int64)
    for j,ss in enumerate(sets):
        for h,old in enumerate(ss):
            for new in range(6):
                if not M[old,new]:continue
                v=list(ss);v[h]=new
                if len(set(v))!=t:continue
                flip=(-1)**sum(a>b for i,a in enumerate(v) for b in v[i+1:])
                out[pos[tuple(sorted(v))],j]-=flip*M[old,new]
    return out

def make():
    mw,T=rep(0,0);D3=differential(3,mw,T);D4=differential(4,mw,T)
    bd=span(D3)
    _,weights=ordw(4,mw);ids=weights[(-1,-2,-3)]
    hi=np.eye(D4.shape[1],dtype=np.int64)[:,ids[0]]
    assert len(ids)==1 and not np.any(D4@hi) and span(np.column_stack((bd,hi))).shape[1]==bd.shape[1]+1
    names=[(a,b) for a,b in product(range(3),repeat=2) if a!=b]+['H12','H23']
    lower21=action(gl[names.index((1,0))],4);lower32=action(gl[names.index((2,1))],4)
    y={(0,2):hi,(1,2):lower21@hi,(0,1):-lower32@hi}
    y['H12']=-lower21@y[0,1];y['H23']=-lower32@y[1,2]
    a=lower21@y['H12'];b=lower32@y['H23']
    assert not np.any(a%2) and not np.any(b%2)
    y[1,0]=a//2;y[2,1]=b//2;y[2,0]=lower32@y[1,0]
    basis=np.column_stack([y[k] for k in names]);assert not np.any(D4@basis)
    allc=np.column_stack((bd,basis));assert span(allc).shape==allc.shape
    assert allc.shape[1]+fmpz_mat(D4.tolist()).rank()==D4.shape[1]
    piv=[]
    for i in range(len(allc)):
        if fmpz_mat(allc[piv+[i]].tolist()).rank()>len(piv):piv.append(i)
    back=fmpq_mat(allc[piv].tolist()).inv()
    # Check the complete equivariance modulo exact ordinary CE forms.
    gener=[np.zeros((3,3),int) for n in names]
    for h,n in enumerate(names):
        if isinstance(n,tuple):gener[h][n]=1
    gener[-2]=np.diag([1,-1,0]);gener[-1]=np.diag([0,1,-1])
    raw=np.column_stack([a.ravel() for a in gener]);gi=[0,1,2,3,4,5,6,7]
    ginv=fmpq_mat(raw[gi].tolist()).inv()
    for j in (0,2,3,5): # four simple root operators
        A=action(gl[j],4)
        E=np.column_stack([(gener[j]@v-v@gener[j]).ravel() for v in gener])
        coeff=ginv*fmpq_mat(E[gi].tolist())
        coords=back*fmpq_mat((A@basis)[piv].tolist())
        got=fmpq_mat([coords.tolist()[k] for k in range(bd.shape[1],coords.nrows())])
        assert coeff==got
    # The image of H4(n,K) is generated as a GL3-module by the ordinary
    # highest-adjoint weight. Keep all independent integer components there.
    mw,T=rep(1,0);_,dom=ordw(4,mw);weight=(-1,-2,-3);ww=dom[weight]
    _,M=diff(4,mw,T);a=M[weight];s=fmpz_mat(a.tolist()) if a.size else fmpz_mat(0,len(ww))
    k,n=s.nullspace();vec=[]
    for col in range(n):
        target=np.zeros((15,8),dtype=object)
        for row,v in enumerate(ww):
            mask,lab=divmod(v,14)
            if lab<8:target[mask,lab]+=int(k[row,col])
        coords=back*fmpq_mat(target[piv].tolist())
        assert fmpq_mat(allc.tolist())*coords==fmpq_mat(target.tolist())
        flat=[coords[bd.shape[1]+x,g] for g in range(8) for x in range(8)]
        units=rational_int(flat)
        if any(units) and fmpz_mat([*vec,units]).rank()>len(vec):vec.append(units)
    assert len(vec)==5
    return names,vec
def run():
    names,vec=make();out=dict(names=names,weight=[-1,-2,-3],rows=vec,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (W/'B5_soft_stabilizer_ce.py',W/'B6_levi_cup.py',Path(__file__))})
    (W/'B6-levi-coefficients.json').write_text(json.dumps(out,indent=1)+'\n')
    print('Levi pairs',[[[names[i//8],names[i%8],x] for i,x in enumerate(v) if x] for v in vec],flush=True)
if __name__=='__main__':run()

