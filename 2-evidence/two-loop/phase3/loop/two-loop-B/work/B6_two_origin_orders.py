"""Exact cubic soft-ideal and corner ranks on five-hard/two-origin sign sections."""
from B6_one_origin_corners import W,json,np,det,parity
from B6_one_origin_exact_orders import primitive
from B5_soft_hard_section_replay import mult
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
from itertools import combinations,permutations,product
from functools import cache
from pathlib import Path
from hashlib import sha256
P=1009
@cache
def setup(h):
    sets=list(combinations(range(5),h));ps=list(permutations(range(5)))
    tab=np.array([[sets.index(tuple(sorted(p[i] for i in s))) for p in ps] for s in sets])
    sg=np.array([[parity(tuple(p[i] for i in s)) for p in ps] for s in sets])
    return sets,tab,sg
PS=list(permutations(range(5)));SG=np.array([parity(p) for p in PS]);KEEP=np.array([i for i,p in enumerate(PS) if p[-1]==4])
def table(z,h):
    sets,ix,sg=setup(h);return np.array([det(z[:h,list(q)]) for q in sets],np.int64)[ix]*sg
def words(hs,letters,cap=99):
    ret=[]
    def extend(out,d):
        if len(out)==len(hs):
            ret.append((d,tuple(setup(len(q))[0].index(q) for q in out)));return
        for q in combinations(letters,hs[len(out)]):
            v=d+int(4 in q)
            if v<=cap and (not out or all(x<=y for x,y in zip(out[-1],q))):extend([*out,q],v)
    extend([],0);return ret
def flags(seed,n,dim):
    gen=np.random.default_rng(seed);z=np.zeros((dim,5),np.int64)
    z[:,:n-1]=gen.integers(-3,4,(dim,n-1));z[:,n-1]=-z[:,:n-1].sum(axis=1)
    v=np.zeros_like(z);h=gen.integers(-2,3,dim)
    if n==4:v[:,:4]=-h[:,None];v[:,4]=4*h
    return z,v
def evaluate(z,hs,ws,indices):
    x=np.array(ws);v=SG[indices]
    ts={h:table(z,h)[:,indices]%P for h in set(hs)}
    for j,h in enumerate(hs):v=v*ts[h][x[:,j]]%P
    return v.sum(axis=1)%P
def pivadd(piv,u):
    v=u.copy()%P
    for j,w in piv.items():
        if v[j]:v=(v-int(v[j])*w)%P
    ii=np.flatnonzero(v)
    if not len(ii):return None
    k=int(ii[0]);piv[k]=v*pow(int(v[k]),-1,P)%P;return k
def exact_order(z,v,hs,ws):
    ts={h:table(z,h) for h in set(hs)};dt={h:table(z+v,h)-ts[h] for h in ts}
    jj=np.array(ws);c=np.zeros((3,len(ws),120),dtype=object);c[0]=SG
    for j,h in enumerate(hs):
        x=ts[h][jj[:,j]];y=dt[h][jj[:,j]]
        c[2]=c[2]*x+c[1]*y;c[1]=c[1]*x+c[0]*y;c[0]*=x
    return c.sum(axis=2)
def corner(hs,ws,cap,dirs,aux):
    n=len(aux)+2;z=np.zeros((3,n,5),np.int64);z[0,:2,:3]=[[3,0,-3],[0,3,-3]]
    for j,ray in enumerate(dirs):
        z[j+1,:2,:3]=-np.array(ray)[:,None];z[j+1,:2,3+j]=3*np.array(ray)
    for i,row in enumerate(aux):
        z[0,2+i,:3]=-sum(row);z[0,2+i,3:]=3*np.array(row)
    cc=list(product(*(range(y+1) for y in cap)));index={c:i for i,c in enumerate(cc)}
    tt={}
    for h in set(hs):
        v={}
        for a,b in product(range(3),repeat=2):
            e=tuple(int(a==k)+int(b==k) for k in (1,2))
            if e not in index:continue
            raw=z[0].copy();raw[0]=z[a,0];raw[1]=z[b,1]
            t=table(raw,h);v[e]=v.get(e,0)+t
        tt[h]={e:x for e,x in v.items() if np.any(x)}
    out=[];ids=np.array(ws)
    for row in ids:
        c={tuple([0]*2):SG.astype(object)}
        for j,h in enumerate(hs):
            p={}
            for a,x in c.items():
                for b,vec in tt[h].items():
                    v=tuple(i+k for i,k in zip(a,b))
                    if v in index:p[v]=p.get(v,0)+x*vec[row[j]]
            c=p
        out.append(sum(c[cap]) if cap in c else 0)
    return list(map(int,out))
def run(shape):
    sh=tuple(shape);hs=tuple(sum(x>i for x in sh) for i in range(sh[0]));d=len(sh)
    src=mult(5,sh);cols=[w for _,w in words(hs,(0,1,2,3))]
    assert src and cols
    # Select a polynomial basis over Q using the independent exact character.
    piv={};gr=[];sr=[]
    for s in range(400):
        z,_=flags(7821+s,5,d);u=evaluate(z,hs,cols,np.arange(120));i=pivadd(piv,u)
        if i is not None:gr.append(u);sr.append(s)
        if len(gr)==src:break
    assert len(gr)==src;ci=list(piv);det0=int(nmod_mat(np.array(gr)[:,ci].tolist(),P).det());assert det0
    ws=[cols[k] for k in ci]
    lam=sh+(0,)*(4-len(sh));dim=[0,0,0]
    for q in product(*(range(b,a+1) for a,b in zip(lam,lam[1:]))):
        u=sum(lam)-sum(q)
        if u<3:dim[u]+=mult(4,tuple(k for k in q if k))
    data=words(hs,(0,1,2,4),2);refs=[[q for e,q in data if e==n] for n in range(3)]
    pi=[{} for _ in dim];ix=[[] for n in dim];obs=[[] for n in dim];tests=[]
    for s in range(600):
        z,v=flags(54681+s,4,d);cur=z.copy();cur[:,4]=v[:,4];active=[]
        for n in range(3):
            if len(pi[n])>=dim[n]:continue
            u=evaluate(cur,hs,refs[n],KEEP)
            if pivadd(pi[n],u) is not None:active.append(n);ix[n].append(s);obs[n].append(u)
        if active:
            a=exact_order(z,v,hs,ws)
            tests.extend(primitive(a[n]) for n in active)
        if all(len(p)==k for p,k in zip(pi,dim)):break
    assert all(len(p)==k for p,k in zip(pi,dim))
    certs=[]
    for n in range(3):
        jj=list(pi[n]);v=int(nmod_mat(np.array(obs[n])[:,jj].tolist(),P).det()) if jj else 1
        assert v;certs.append(dict(rows=ix[n],column_indices=jj,det=v))
    order_matrix=fmpz_mat(tests) if tests else fmpz_mat(0,src)
    k,n=order_matrix.nullspace();V=fmpz_mat([primitive([k[j,i] for j in range(src)]) for i in range(n)]).transpose() if n else fmpz_mat(src,0)
    assert not any(order_matrix*V) and V.rank()==n
    rr={}
    if sh==(8,8,3):
        rr['3330']=corner(hs,ws,(0,3),((0,1),(1,2)),((1,0),))
        q=[corner(hs,ws,(1,2),((0,1),(1,2)),((1,w),)) for w in (0,1,-1,2)]
        # For a cubic polynomial, 6 times its linear coefficient is -3p(0)+6p(1)-2p(-1)-p(2).
        rr['3321 symmetric times six']=[-3*a+6*b-2*c-e for a,b,c,e in zip(*q)]
    if sh==(8,8,2,1):rr['3321 hook']=corner(hs,ws,(1,2),((0,1),(1,2)),((1,0),(0,1)))
    if sh==(9,9):rr['higher 3300']=corner(hs,ws,(4,3),((0,1),(1,2)),())
    a=fmpz_mat(list(rr.values()))*V if rr else None
    data=dict(shape=sh,input_hash=sha256(Path(__file__).read_bytes()).hexdigest(),basis_words=ws,basis_certificate=dict(rows=sr,det=det0),dimension=src,targets=dim,determining=certs,order_matrix=tests,kernel=[[str(v) for v in q] for q in V.tolist()],kernel_dimension=n,corners=rr,values_on_kernel=[[str(v) for v in q] for q in a.tolist()] if a is not None else [],corner_rank=a.rank() if a is not None else None)
    (W/('B6-two-origin-orders-'+''.join(map(str,sh))+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(sh,src,dim,n,data['corner_rank'],data['values_on_kernel'],flush=True)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:] or ['883','8821','99']:run(tuple(map(int,s)))


