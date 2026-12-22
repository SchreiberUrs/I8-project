"""Actual Sym^2(K) fourth-orbital image and its terminal Levi basis."""
from B6_levi_coefficients import W,rep,ordw,diff,np,gl,fmpz_mat,fmpq_mat,Path,sha256,json,differential,span,action,rational_int
from itertools import combinations_with_replacement,product
from collections import deque
from math import lcm
from B6_euler_levi import prim
NAMES=[(a,b) for a,b in product(range(3),repeat=2) if a!=b]+['H12','H23']
PAIRS=list(combinations_with_replacement(range(8),2))
def hard_matrices():
    g=[np.zeros((3,3),np.int64) for h in NAMES]
    for h,n in enumerate(NAMES):
        if isinstance(n,tuple):g[h][n]=1
    g[-2]=np.diag([1,-1,0]);g[-1]=np.diag([0,1,-1])
    raw=np.column_stack([a.ravel() for a in g]);back=fmpq_mat(raw[:8].tolist()).inv()
    act=[]
    for z in g:
        a=np.column_stack([(z@k-k@z).ravel() for k in g]);q=back*fmpq_mat(a[:8].tolist())
        M=np.array([[int(y) for y in row] for row in q.tolist()],np.int64);assert np.array_equal(raw@M,a)
        C=np.zeros((36,36),np.int64)
        for j,p in enumerate(PAIRS):
            for h,k in enumerate(p):
                for new in range(8):
                    pp=list(p);pp[h]=new
                    C[PAIRS.index(tuple(sorted(pp))),j]+=M[new,k]
        act.append(C)
    return act

def terminal_basis():
    act=hard_matrices();H1=np.diag(act[6]);H2=np.diag(act[7])
    assert np.array_equal(act[6],np.diag(H1)) and np.array_equal(act[7],np.diag(H2))
    basis=[];meta=[]
    for k in (0,1,2):
        active=np.flatnonzero((H1==k)&(H2==k))
        cons=fmpz_mat(np.vstack((act[0][:,active],act[3][:,active])).tolist())
        n,dim=cons.nullspace();assert dim==1
        v=np.zeros(36,np.int64);v[active]=prim([n[i,0] for i in range(len(active))])
        q=deque([(v,())]);count=0
        while q:
            vec,word=q.popleft()
            if not np.any(vec):continue
            t=vec.tolist()
            if fmpz_mat(basis+[t]).rank()==len(basis):continue
            basis.append(t);meta.append((k,word));count+=1
            for j in (2,5):q.append((act[j]@vec,(*word,j)))
        assert count==(1,8,27)[k]
    mat=fmpq_mat(basis).transpose().inv();den=lcm(*(int(x.q) for x in mat))
    return meta,[[int(x*den) for x in row] for row in mat.tolist()],den

def adjoint_forms():
    mw,A=rep(0,0);D3=differential(3,mw,A);D4=differential(4,mw,A);bd=span(D3)
    _,weights=ordw(4,mw);idx=weights[(-1,-2,-3)];assert len(idx)==1
    v=np.eye(15,dtype=np.int64)[:,idx[0]]
    l=action(gl[2],4);m=action(gl[5],4)
    z={(0,2):v,(1,2):l@v,(0,1):-m@v}
    z['H12']=-l@z[0,1];z['H23']=-m@z[1,2]
    z[1,0]=(l@z['H12'])//2;z[2,1]=(m@z['H23'])//2;z[2,0]=m@z[1,0]
    f=np.column_stack((bd,*[z[n] for n in NAMES]));assert not np.any(D4@f)
    ids=[]
    for i in range(len(f)):
        if fmpz_mat(f[ids+[i]].tolist()).rank()>len(ids):ids.append(i)
    back=fmpq_mat(f[ids].tolist()).inv();return f,ids,back,bd.shape[1]

def image(weight):
    mw,T=rep(2,1);origin=list(combinations_with_replacement(range(14),2))
    f,ids,back,b=adjoint_forms()
    _,g=ordw(4,mw);indices=g[weight]
    _,d=diff(4,mw,T);A=d[weight]
    a=fmpz_mat(A.tolist()) if A.size else fmpz_mat(0,len(indices))
    kernel,dim=a.nullspace();res=[]
    for n in range(dim):
        dest=np.zeros((15,36),dtype=object)
        for j,v in enumerate(indices):
            form,t=divmod(v,105);p=origin[t]
            if p[1]<8:dest[form,PAIRS.index(p)]+=int(kernel[j,n])
        coords=back*fmpq_mat(dest[ids].tolist())
        assert fmpq_mat(f.tolist())*coords==fmpq_mat(dest.tolist())
        row=rational_int([coords[b+x,g] for g in range(36) for x in range(8)])
        if any(row) and fmpz_mat(res+[row]).rank()>len(res):res.append(row)
    return res
def run():
    meta,back,den=terminal_basis();v=image((-2,-2,-2))
    assert len(meta)==36 and v
    files=[Path(__file__),W/'B6_levi_coefficients.py',W/'B5_soft_stabilizer_ce.py']
    doc=dict(terminal_basis=meta,terminal_inverse_numerators=back,terminal_inverse_denominator=den,weight=[-2,-2,-2],rows=v,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in files})
    (W/'B6-levi-square.json').write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('symmetric Levi basis and zero-weight image',len(meta),len(v),den,flush=True)
if __name__=='__main__':run()

