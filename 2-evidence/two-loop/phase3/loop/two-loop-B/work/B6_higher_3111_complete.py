"""A determining set for every first-higher 3111 Taylor value of regular one-origin sections."""
from B6_one_origin_higher import W,json,np,sha256,Hook,raw_int,P,nmod_mat,Path
from flint import fmpz_mat
from itertools import permutations,product
from B6_one_origin_exact_orders import primitive

def frame(seed):
    return np.random.default_rng(130023+seed).integers(-3,4,(2,3))
hard=np.array([[1,0,-1],[0,1,-1]])
sym=list(permutations(range(3)))
# Each monomial has multidegree one of the three permutations of (3,2,2).
mon=[(deg,e) for deg in sorted(set(permutations((3,2,2)))) for e in product(*(range(x+1) for x in deg))]
def universal(seed):
    rays=frame(seed)
    def values(a):
        v=np.zeros(len(mon),np.int64)
        for p in sym:
            x,y=(hard[:,list(p[:2])]@a).tolist()
            v+=np.array([prod0(x,y,deg,e) for deg,e in mon],np.int64)
        return v
    cyc=[(0,1,2),(1,2,0),(2,0,1)]
    out=np.zeros(len(mon),np.int64)
    for c,p in zip((2,-1,-1),cyc):
        q=(p[1],p[0],p[2])
        out+=c*(values(rays[:,p])-values(rays[:,q]))
    return (out%P).tolist()
def prod0(x,y,deg,e):
    z=1
    for j in range(3):z*=x[j]**e[j]*y[j]**(deg[j]-e[j])
    return z

def exact_table(f,ws,seed,aux):
    z=np.zeros((4,6),np.int64);v=np.zeros_like(z)
    z[:2,:3]=[[3,0,-3],[0,3,-3]]
    for i,a in enumerate([*frame(seed),*np.array(aux)]):
        target=v if i<2 else z
        target[i,:3]=-sum(a);target[i,3:]=3*a
    zeros,plus,minus=(raw_int(f,k) for k in (z,z+v,z-v));data=[]
    for a,b,c in zip(zeros,plus,minus):
        assert not np.any((b-c)%2)
        data.append([a,(b-c)//2,(b+c)//2-a])
    ps=np.array([q[0] for q in ws]).T
    ids=[(2,[q[2] for q in ws]),(1,[q[1] for q in ws]),*[(0,p) for p in ps]]
    co=np.zeros((8,len(ws),len(f.sg)),np.int64);co[0]=f.sg
    for k,ix in ids:
        terms=[q[ix] for q in data[k]]
        if co.dtype!=object:
            bound=int(np.max(np.abs(co)))*sum(int(np.max(np.abs(t))) for t in terms)
            if bound>=2**62:co=co.astype(object)
        nxt=np.zeros_like(co)
        for j,t in enumerate(terms):nxt[j:]+=co[:8-j]*t
        co=nxt
    if co.dtype!=object and int(np.max(np.abs(co[7])))*len(f.sg)>=2**62:co=co.astype(object)
    return [int(x) for x in co[7].sum(axis=1)]

def run():
    ps=[W/'B6-one-origin-exact-orders.json',W/'B5-one-soft-hook.json',W/'B6-one-origin-complete.json',W/'B6-higher-low-bose.json']
    rec=json.loads(ps[0].read_bytes());ws=json.loads(ps[1].read_bytes())['words']
    ker=fmpz_mat(rec['kernel']).transpose()
    assert json.loads(ps[-1].read_bytes())['counts']['3111']['1']==6
    f=Hook(6);basis=[];chosen=[]
    for seed in range(100):
        row=universal(seed)
        if nmod_mat([*basis,row],P).rank()>len(basis):basis.append(row);chosen.append(seed)
        if len(basis)==6:break
    assert len(basis)==6
    # Six independent functionals in the six-dimensional character space make these samples determining.
    piv=[];m=np.array(basis)
    for j in range(m.shape[1]):
        if nmod_mat(m[:,piv+[j]].tolist(),P).rank()>len(piv):piv.append(j)
        if len(piv)==6:break
    minor=int(nmod_mat(m[:,piv].tolist(),P).det());assert minor
    pol=[((1,1,0),(0,0,1)),((1,0,0),(0,0,1)),((0,1,0),(0,0,1))]
    vals=[]
    for seed in chosen:
        a,b,c=[exact_table(f,ws,seed,aux) for aux in pol]
        rr=fmpz_mat([[x-y-z for x,y,z in zip(a,b,c)]])*ker
        vals.append(rr.tolist()[0]);print('determining exact seed',seed,flush=True)
    exact=fmpz_mat(vals);mn=[[int(x) for x in row] for row in rec['on_kernel']]
    whole=fmpz_mat([*mn,*vals]);v,dim=whole.nullspace()
    witness=[primitive([v[i,j] for i in range(7)]) for j in range(dim)]
    assert not any(whole*fmpz_mat(witness).transpose()) if dim else True
    out=dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in [*ps,Path(__file__)]},seeds=chosen,universal_columns=piv,prime=P,universal_minor=minor,values=[[str(y) for y in row] for row in vals],rank=exact.rank(),augmented_rank=whole.rank(),invisible_kernel=witness)
    (W/'B6-higher-3111-determining.json').write_text(json.dumps(out,indent=1)+'\n')
    print('characteristic-zero 3111 first higher / including all minimal ranks',out['rank'],out['augmented_rank'],witness,flush=True)
if __name__=='__main__':run()

