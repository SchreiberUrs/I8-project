"""The 3,375 generally covariant R^2 F^7 witnesses on Clebsch ensembles, split by their first charged angular pole."""
from clebsch_exact_nine_angular import *
from clebsch_nine_form_boundary import shuffles
PAIR=[list(combinations([j for j in range(7) if j!=k],2)) for k in (4,5,6)]
NAMED=(PAIR[0].index((3,6))*15+PAIR[1].index((0,2)))*15+PAIR[2].index((3,4))
@lru_cache(None)
def metric_heads():
    a=[]
    for o,ax in product(range(2),range(4)):
        bi=8+o;h=hc.geom()[bi];fp=ewed(h,hc.exceptional(o,ax)[bi][1]);ys=[]
        for b in BAS:
            _,H,_=partner_seed(o,ax,b)
            ys.append([H.get((5+i,10),0) for i in range(4)])
        a.append((fp,ys,Q(-2) if o==0 else Q(-1,128)))
    return a
def g4(vs):
    w=np.asarray(vs,dtype=np.int64)
    out=np.zeros((9,9,9,9),dtype=np.int64)
    for I in permutations(range(4)):
        sg=(-1)**sum(i>j for k,i in enumerate(I) for j in I[k+1:])
        out+=sg*np.einsum('i,j,k,l->ijkl',*(w[:,u] for u in I))
    return out
def geom_curv(d,i):
    waves=list(fields(d,i));sc=lcm(*(Q(x).denominator for h,c in waves for x in h),*(Q(x).denominator for h,c in waves for x in c))
    h=[[int(x*sc) for x in k[:4]] for k,c in waves];ff=np.zeros((9,4,4),dtype=object)
    for a,(_,C) in enumerate(waves):
        for j,k in combinations(range(4),2):
            z=C.get(1<<(5+j)|1<<(5+k)|1<<9,0)*sc**2;assert int(z)==z
            ff[a,j,k]=int(z);ff[a,k,j]=-int(z)
    hs=np.asarray(h,dtype=object);cov=ff@hs.T
    # cov[form, vector index, momentum label]
    e=np.asarray(hs@cov//sc**4,np.int64)
    d2=np.zeros((9,9),dtype=object)
    for a,b,c,dd in permutations(range(4)):
        v=(a,b,c,dd);sg=(-1)**sum(x>y for j,x in enumerate(v) for y in v[j+1:])
        d2+=sg*ff[:,a,b,None]*ff[None,:,c,dd]
    d2=np.array(d2//sc**4,np.int64)
    _,fz=d['support'][i];V=d['frames'][str(fz)]
    orig=[tuple(a+b for a,b in zip(k,r)) for k,r in product(V[:3],V[3:])];ds=g4(orig)
    # coeff[beta,merged,derivative leg 4,component]. This omits 1/rho(h_m).
    coeff=np.zeros((3,9,9,4),dtype=object)
    for fp,ys,trace in metric_heads():
        work=np.zeros((9,4),dtype=object)
        for a in range(4):
            for j,k in combinations(range(4),2):
                if a in (j,k):continue
                mask=(1<<j)|(1<<k)|16
                sg=(-1)**(mask% (1<<a)).bit_count()
                work[:,a]+=sg*fp.get(mask|(1<<a),0)*ff[:,j,k]
        for l,v in enumerate(ys):
            dx=hs@np.asarray(v,dtype=object)
            coeff[l]+=-Q(192,8)*trace*work[:,None,:]*dx[None,:,None]
    kd=lcm(*(Q(v).denominator for v in coeff.ravel()));coeff=np.asarray([int(v*kd) for v in coeff.ravel()],dtype=object).reshape(coeff.shape)
    # Contract the remaining horizontal index into cov_a(h_j). Only 9^4 combinations need be considered.
    out=(coeff.reshape(-1,4)@cov.transpose(1,0,2).reshape(4,81)).reshape(3,9,9,9,9)
    rho=d['charged_recoil']['covector'];den=[sum(x*y for x,y in zip(k,rho)) for k in h]
    return e,d2,ds,out,hs,den,kd*sc**5

def curvature_words(d,i,e,d2,ds):
    m0,g=d['support'][i];m,n=map(tuple,d['margins'][m0]);mi,*v=shuffles(m,n)
    geom=d2[v[0],v[1]]*ds[v[0],v[1],v[2],v[3]]
    z=[np.array([e[v[k],v[a],v[b]] for a,b in u]) for k,u in zip((4,5,6),PAIR)]
    use=(geom!=0)&np.any(z[0],axis=0)&np.any(z[1],axis=0)&np.any(z[2],axis=0)
    out=[]
    for mm in range(9):
        keep=use&(mi==mm);y=z[1][:,keep].T;w=z[2][:,keep].T
        out.append((geom[keep],z[0][:,keep],(y[:,:,None]*w[:,None,:]).reshape(-1,225),[x[keep] for x in v]))
    return out

def coeff_curv(d,i,p,onlybase=False):
    e,d2,ds,out,h,den,kd=geom_curv(d,i);out=np.asarray(out%p,np.int64)
    words=curvature_words(d,i,e,d2,ds);rows=np.zeros((9,3,3375),np.int64)
    for m,(geom,L,R,v) in enumerate(words):
        if not len(geom):continue
        assert (p-1)**2*len(geom)<2**53
        RR=(R%p).astype(np.float64)
        for l in range(3):
            t=(e[v[2],m,v[5]]*out[l,m,v[4],v[3],v[6]]+e[v[3],m,v[6]]*out[l,m,v[4],v[2],v[5]])%p*geom%p
            g=t*pow(int(kd*den[m])%p,-1,p)%p
            res=((g*L%p).astype(np.float64)@RR).astype(np.int64)%p
            rows[m,l]=res.ravel()
    return rows
def bank(d,i,p):
    C=coeff_curv(d,i,p);coef=np.array([21,15,-19],np.int64)
    baseline=coef@C.sum(axis=0)%p
    H,red=params(d,i,p);groups={}
    for j,h in enumerate(H):groups.setdefault(tuple(h),[]).append(j)
    D=[]
    for ids in groups.values():
        h=red[ids[0]];a=next(j for j,x in enumerate(h) if x);t=C[ids].sum(axis=0)%p
        for j in range(3):
            if j!=a:D.append((h[a]*t[j]-h[j]*t[a])%p)
    return baseline,D
def scan(p=1009,cap=214,save=False):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());B=[];A=[];st=monotonic()
    for i in range(cap):
        b,a=bank(d,i,p);B.append(b);A.extend(a)
        if (i+1)%40==0:print('curvature ensembles',i+1,'seconds',round(monotonic()-st,1),flush=True)
    M=np.array(B,np.int64);ang=np.array(A,dtype=np.uint16);n=np.array([int(q)%p for q in d['numerators'][:cap]],np.int64)*pow(int(d['denominator']),-1,p)%p
    print('fixed curvature rank',rank(M,p),'signed named',-int((n@M)[NAMED])%p,'nonzero normalized columns',np.count_nonzero(n@M%p),'seconds',round(monotonic()-st,1),flush=True)
    if save:np.savez_compressed(hc.HERE/('clebsch-curvature-angular-'+str(p)+'.npz'),baseline=M.astype(np.uint16),angular=ang)
    return M,ang
if __name__=='__main__':scan(*map(int,[a for a in sys.argv[1:] if not a.startswith('--')]),save='--save' in sys.argv)
