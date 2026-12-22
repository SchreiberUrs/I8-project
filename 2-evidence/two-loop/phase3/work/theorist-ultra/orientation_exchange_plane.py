"""A split pair of normal directions retains the mixed-power estimate and exchanges the two charged orientations."""
from pure_form_charged_chart import *
from charged_killing_born import upper_pull,rotmom
def mat():
    Hr=np.array([4,2,2,3],np.int64);P=np.eye(5,dtype=np.int64);P[:,4]=np.r_[-Hr,-1]
    T=np.zeros((10,10),dtype=np.int64);T[:5,:5]=P;T[5:,5:]=-P.T
    Gm=np.zeros_like(T);Gm[:5,5:]=Gm[5:,:5]=np.eye(5,dtype=np.int64)
    assert np.array_equal(P@P,np.eye(5,dtype=np.int64)) and np.array_equal(T.T@Gm@T,-Gm)
    return T
def transform(T,X):
    ans={}
    for m,c in X.items():
        z={0:c}
        for i in range(10):
            if m>>i&1:z=ct.exterior(z,{1<<j:int(v) for j,v in enumerate(T[:,i]) if v})
        assert not m>>10
        ans=sums((1,ans),(1,z))
    return ans
def positive(o,u,rho):
    k=hc.geom()[8+o]
    C=sums(*((x,hc.exceptional(o,a)[8+o][1]) for a,x in enumerate(u) if x))
    # New transported screen f4/k4 on each leg. Gauge-invariant external curvatures agree with the original screen.
    v=sums((1,C),(-Q(1,k[4]),wedge(k,G['formcontract'](C,4))))
    assert wedge(k,v)==wedge(k,C) and not G['formcontract'](v,4)
    return upper_pull(v,rho)
def choose():
    H=np.array([4,2,2,3],np.int64)
    for seed in range(33121,34000):
        rng=np.random.default_rng(seed);D=rng.integers(-6,7,(8,4));D[-1]=-D[:-1].sum(axis=0)
        B=np.zeros((8,4,4),np.int64);bb=rng.integers(-7,8,(8,3,3));B[:,1:,1:]=bb-bb.transpose(0,2,1)
        U=np.einsum('tij,tj->ti',B,D);good=[]
        for size in range(2,9):
            for I in combinations(range(8),size):
                jj=list(I);s=int((H if size==8 else D[jj].sum(axis=0))@U[jj].sum(axis=0))
                if not s:break
                good.append((I,s))
            else:continue
            break
        if len(good)==247:return seed,D,B,good
    raise RuntimeError('no suitable neutral split')
def main():
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());T=mat();rhos,theta,V,U,low=chart(d)
    H=np.array([Q(4),Q(2),Q(2),Q(3)],dtype=object);a=np.array([Q(1,21),Q(0),Q(0),Q(0)],dtype=object)
    w1=np.r_[H/2,1,np.zeros(5,dtype=int)];w2=np.r_[-a,0,np.zeros(4,dtype=int),1]
    assert np.array_equal(T@w1,-w1) and np.array_equal(T@w2,w2) and sum(w1[:5]*w2[5:])==1
    for j,(v,u) in enumerate(zip(V,U)):
        rho,th=rhos[j//2],theta[j//2]
        C0=positive(0,u,rho);C1=positive(1,u,rho)
        assert not sums((1,C1),(256,transform(T,C0)))
        for Z in (th,ann(H,v,rho)):
            z=[]
            for o in (0,1):
                ks=hc.geom()[9-o];X=ct.exterior({1<<j:x for j,x in enumerate(v) if x},ct.exterior(lift_cov(ks,Z),lift_cov(ks,rho)))
                z.append(sums((-Q(1,8),X)))
            assert transform(T,z[0])==z[1]
        q0=np.asarray(rotmom(hc.geom()[8],rho)[:10],dtype=object);q1=np.asarray(rotmom(hc.geom()[9],rho)[:10],dtype=object)
        assert np.array_equal(T@q0,q1)
    for h,c in fields(d,37):assert transform(T,c)==c
    seed,D,B,good=choose()
    g,_=d['support'][0];occ=np.array(d['occupation_tables'][str(g)][0]).ravel()
    h0=np.asarray([h[:4] for (h,c),n in zip(fields(d,0),occ) for _ in range(n)],dtype=object)
    for x in range(1,260):
        hh=h0+x*D;uu=np.asarray([bb@t for bb,t in zip(B,hh)],dtype=object)
        if all(hh[list(I)].sum(axis=0)@uu[list(I)].sum(axis=0) for I,_ in good):break
    else:raise ArithmeticError
    w=-uu.sum(axis=0)/2;z=a*(w@H)/2
    def lift(v):return np.r_[v,-(v@H)/2]
    for rho in rhos:
        for delta in (Q(1),Q(7,3)):
            zero=np.zeros(4,dtype=object);waves=[(np.r_[h,0],delta*lift(v)) for h,v in zip(hh,uu)]
            waves.extend([(np.r_[delta*z,1],np.r_[rho,0]+delta*lift(w)),(np.r_[-H-delta*z,-1],-np.r_[rho,0]+delta*lift(w))])
            assert not np.any(sum(v for v,wv in waves)) and not np.any(sum(wv for v,wv in waves))
            for v,wv in waves:
                assert not v@wv and not (v@w1[5:]+wv@w1[:5]) and not (v@w2[5:]+wv@w2[:5])
    print('all eight normalized and eight zero-volume end states obey the orientation exchange; split normal Gram (0,1;1,0)',flush=True)
    print('universal mixed regulator seed',seed,'explicit proper+full mass slopes',len(good),'minimum abs leading squared-mass slope',min(abs(2*s) for I,s in good),'sample split',x,flush=True)
if __name__=='__main__':main()

