"""Paired normal-frame reflections for the absolute jets on a q-dimensional normal velocity space."""
from normal_jet_spherical import *
from itertools import permutations
from math import lcm
def safe_fold(mu,Y,Yi,p):
    r=len(mu);a=conjugate(mu)+(0,)*8;part=tuple(v for v in (a[i]-(r+1)//2 for i in range(4)) if v)
    k=len(part);sz=len(Y[0]);one=np.ones(sz,np.int64);F=np.stack(Y+Yi);Z=(-F*F)%p
    H=sym(Z if r%2 else np.vstack((Z,one)),12,p)
    total=np.zeros(sz,np.int64)
    for pr in permutations(range(k)):
        u=one.copy()
        for i,c in enumerate(pr):
            a=part[i]-i+c;b=part[i]-i-c-(0 if r%2 else 2)
            u=u*((H[a] if a>=0 else 0)+(1 if r%2 else -1)*(H[b] if b>=0 else 0))%p
        total+=(-1)**sum(x>y for j,y in enumerate(pr) for x in pr[:j])*u
    total%=p
    if r%2:
        for x,y in zip(Y,Yi):total=total*(x-y)%p
        if k:total=total*pow(2,-1,p)%p
    return total
def calc(case,types,q,N,p,flip):
    root=np.array([pow(primitive(N,p),i,p) for i in range(N)],np.int64);ii=primitive(4,p)
    def rv(a):return root[a%N]
    def rv2(a):return rv(2*a)
    if not flip:
        items=[(a+b,s*t) for a,s in chamber(q,N) for b,t in chamber(7-q,N)]
        grid=np.array([v for v,s in items],np.int64).T;den=np.array([s for v,s in items],np.int64)
        ones=np.ones(len(items),np.int64);half=[rv(a) for a in grid];inv=[rv(-a) for a in grid]
        vv=[]
        for a,dim in zip((grid[:q//2],grid[q//2:]),(q,7-q)):
            vec=[ones] if dim%2 else []
            for i in range(len(a)):
                vec.extend((rv2(a[i]),rv2(-a[i])))
                rr=([a[i]] if dim%2 else [])+[a[i]+s*a[j] for j in range(i) for s in (-1,1)]
                for u in rr:den=den*(1-rv2(u))%p*(1-rv2(-u))%p
            vv.append(np.stack(vec))
        V,NV=vv;order=N**3
    else:
        inds=list(combinations(range(1,(N+1)//2),2)) if q in (1,2) else list(product(range(1,(N+1)//2),repeat=2))
        x,y=np.array(inds,np.int64).T;ones=np.ones(len(inds),np.int64);den=ones.copy()
        # Each odd-dimensional improper factor is -g on the corresponding proper torus.
        if q==1:
            V=np.stack([-ones]);NV=np.stack([ones,-ones,rv2(x),rv2(-x),rv2(y),rv2(-y)])
            rr=(2*x,2*y,x+y,x-y);half=[ii*ones,rv(x),rv(y)];inv=[-ii*ones,rv(-x),rv(-y)]
        elif q==2:
            V=np.stack([ones,-ones]);NV=-np.stack([ones,rv2(x),rv2(-x),rv2(y),rv2(-y)])
            rr=(x,y,x+y,x-y);half=[ii*ones,ii*rv(x)%p,ii*rv(y)%p];inv=[-ii*ones,-ii*rv(-x)%p,-ii*rv(-y)%p]
        else:
            V=-np.stack([ones,rv2(y),rv2(-y)]);NV=np.stack([ones,-ones,rv2(x),rv2(-x)])
            rr=(2*x,y);half=[ii*ones,rv(x),ii*rv(y)%p];inv=[-ii*ones,rv(-x),-ii*rv(-y)%p]
        for u in rr:den=den*(1-rv2(u))%p*(1-rv2(-u))%p
        order=N**2
    Y=[];Yi=[]
    for a,b in product((0,1),repeat=2):
        H=(half,inv);Y.append(H[0][0]*H[a][1]%p*H[b][2]%p);Yi.append(H[1][0]*H[1-a][1]%p*H[1-b][2]%p)
    b=len(ones);fc=char(np.vstack((weights(np.stack(Y+Yi),8,p),np.full((1,b),p,np.int64))))
    vc=char(np.vstack((sym(V%p,9,p),np.full((1,b),p,np.int64))));H=sym(NV%p,13,p)
    def h(k):return H[k] if k>=0 else 0
    tar=np.stack([((h(a)-h(a-2)) if not z else (h(a)-h(a-2))*(h(z)-h(z-4))-(h(a+1)-h(a-3))*(h(z-1)-h(z-3)))%p for a,z in types])
    assert b*(p-1)**2<2**62
    fold={mu:safe_fold(mu,Y,Yi,p) for mu,nu in case if mu==tuple(8-v for v in reversed(mu))}
    ret=np.zeros((2,len(case),len(types)),np.int64);by=defaultdict(list)
    for i,(mu,nu) in enumerate(case):by[nu].append(i)
    for nu,ids in by.items():
        wt=vc(nu)*den%p
        for kind in (0,1):
            ii0=ids if not kind else [i for i in ids if case[i][0] in fold]
            if not ii0:continue
            A=np.stack([fc(case[i][0]) if not kind else fold[case[i][0]] for i in ii0])
            ret[kind,ii0]=((A*wt%p)@tar.T%p)*pow(order,-1,p)%p
    return ret
def run(save):
    norm=load(ROOT/'normal-jet-spherical.json');types=norm['types'];rows=[];logs=[]
    orig={(tuple(mu),tuple(nu)):I for n,j,m,mu,nu,*a,I in load(TRACK/'A0020-gale-rank.json')['rows']}
    for q in (1,2,3):
        group=[(tuple(mu),tuple(nu),v) for qq,mu,nu,v in norm['rows'] if q==qq]
        case=[(mu,nu) for mu,nu,v in group];bd=max(max(v) for mu,nu,v in group);mod=1
        R=np.zeros((3,len(case),len(types)),object);ps=[]
        def do(N,p):
            a=calc(case,types,q,N,p,False);b=calc(case,types,q,N,p,True)
            assert all(np.array_equal(a[0,i],np.array(v)%p) for i,(_,__,v) in enumerate(group))
            return np.stack((b[0],a[1],b[1]))
        for p in primes(lcm(4,53)):
            ts=do(53,p);R+=mod*((ts.astype(object)-R)*pow(mod,-1,p)%p);ps.append(p);mod*=p
            if mod>2*bd:break
        for ix,v in np.ndenumerate(R):
            if 2*v>mod:R[ix]-=mod
        pp=next(primes(lcm(4,59)));assert np.array_equal(R%pp,do(59,pp))
        for i,(mu,nu,v) in enumerate(group):
            e,t,u=[list(map(int,R[j,i])) for j in range(3)]
            assert all(abs(a)<=m and (a+m)%2==0 for a,m in zip(e,v)),(q,mu,nu,e,v)
            phys=[(a+m)//2 for a,m in zip(e,v)]
            assert sum(phys)>=orig[mu,nu],(q,mu,nu,sum(phys),orig[mu,nu])
            fixed=mu==tuple(8-a for a in reversed(mu))
            signed=[(a+b)//2 for a,b in zip(t,u)] if fixed else None
            if fixed:assert all((a+b)%2==0 and abs(s)<=c and (s+c)%2==0 for a,b,s,c in zip(t,u,signed,phys)),(q,mu,nu)
            rows.append([q,mu,nu,phys,signed])
        logs.append([q,bd,ps,pp]);print(q,len(case),bd,flush=True)
    for nm in ('normal_jet_spherical.py',Path(__file__).name):pins[nm]=sha256((ROOT/nm).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,types=types,grids=[53,59],runs=logs,rows=rows)
    if save:(ROOT/'normal-jet-reflections.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
