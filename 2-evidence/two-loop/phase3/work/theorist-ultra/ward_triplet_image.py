"""Physical hard-triple image in the noncollinear four-leg Ward line at the simplex."""
from ward_physical_fock import *
from itertools import permutations
from time import monotonic

class Triplet:
    def __init__(self,p):
        self.p=p
        n0=3**8
        pos=np.indices((3,)*8).reshape(8,n0).T
        bit=(1<<np.arange(8,dtype=np.int64))
        inv=np.ones((256,256),np.int64)
        for a in range(256):
            for b in range(256):
                inv[a,b]=(-1)**sum((a>>(j+1)).bit_count() for j in range(8) if b>>j&1)
        size=np.array([i.bit_count() for i in range(256)])
        data=np.empty((256*n0,5),np.int32)
        key=np.empty(256*n0,np.int32)
        for m in range(256):
            both=(bit&m)!=0
            occ=[np.where(both,pos!=i,pos==i)@bit for i in range(3)]
            a,b,c=occ
            # For a doubled flavour, pos is its unique missing hard site.
            factors=np.where(both,np.take([-1,-6,1],pos),np.take([1,-1,7],pos))
            k=factors.prod(axis=1)*inv[a,b]*inv[a,c]*inv[b,c]*inv[255,m]
            sl=slice(m*n0,(m+1)*n0)
            data[sl]=np.column_stack([a,b,c,np.full(n0,m),k%p]);key[sl]=81*size[a]+9*size[b]+size[c]
        order=np.argsort(key,kind='stable');self.data=data[order]
        self.ends=np.searchsorted(key[order],np.arange(730))
        self.degree=np.zeros((9,256),np.int64)
    def maps(self,degs):
        a,b,c=degs;k=81*a+9*b+c
        return self.data[self.ends[k]:self.ends[k+1]].T
    def apply(self,table,x):
        a,b,c,m,k=table
        vals=k.astype(np.int64)*x[0][a]%self.p*x[1][b]%self.p*x[2][c]%self.p
        assert len(m)*(self.p-1)<2**53
        return np.bincount(m,weights=vals,minlength=256).astype(np.int64)%self.p

def full(v,d):
    a=np.zeros(256,np.int64);a[leg_masks(d)]=v;return a

def run(p,save):
    st=monotonic();trip=Triplet(p);rng=np.random.default_rng(6107)
    fields={}
    for d in range(9):
        blocks,_=physical_blocks(d,p)
        for s in sorted({s for _,s,b in blocks}):
            fields[s,4-d]=np.column_stack([b for _,f,b in blocks if f==s])
    checks=0
    for ds in ((0,8,4),(2,4,5),(5,3,4),(3,2,3),(7,3,4),(1,5,6),(8,0,0),(8,8,0)):
        table=trip.maps(ds);m=sum(ds)-8
        xv=[full(rng.integers(0,p,len(leg_masks(d))),d) for d in ds]
        y=trip.apply(table,xv)[leg_masks(m)]
        for g in range(3):
            z=np.zeros(256,np.int64)
            for i,d in enumerate(ds):
                u=xv.copy();u[i]=full(generators(d)[g]@xv[i][leg_masks(d)]%p,d);z+=trip.apply(table,u)
            assert np.array_equal(z[leg_masks(m)]%p,generators(m)[g]@y%p),(ds,g)
            checks+=1
    for m in range(256):
        a,b,c,mt,v=trip.maps((0,8,m.bit_count()))
        match=np.flatnonzero((a==0)&(b==255)&(c==m))
        assert len(match)==1 and mt[match[0]]==m and v[match[0]]==1
    result=[]
    for profile in combinations_with_replacement(TYPES,3):
        m=4-sum(q for s,q in profile)
        if not 0<=m<=8:continue
        blocks,inv=physical_blocks(m,p);wins={};sizes=[b.shape[1] for _,_,b in blocks];cut=np.cumsum([0]+sizes)
        for states in sorted(set(permutations(profile))):
            ds=tuple(4-q for s,q in states);table=trip.maps(ds)
            for sample in range(2):
                xv=[]
                for d,state in zip(ds,states):
                    B=fields[state];xv.append(full(B@rng.integers(0,p,B.shape[1])%p,d))
                y=trip.apply(table,xv)[leg_masks(m)]
                coords=inv@y%p
                for i,(name,_,__ ) in enumerate(blocks):
                    part=coords[cut[i]:cut[i+1]]
                    if name not in wins and np.any(part):
                        k=int(np.flatnonzero(part)[0]);wins[name]=[states,sample,k,int(part[k])]
            if len(wins)==len(blocks):break
        result.append([profile,m,wins])
    pins={name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest() for name in (Path(__file__).name,'ward_physical_fock.py','ward_hard_triplet.py','ward_simplex_representations.py')}
    z=dict(prime=p,seed=6107,input_sha256=pins,nonzero_raw_triplet_coefficients=len(trip.data),equivariant_controls=checks,canonical_controls=256,
           physical_fibre=[[d,[[n,f,b.shape[1]] for n,f,b in physical_blocks(d,p)[0]]] for d in range(9)],rows=result)
    if save:(ROOT/f'ward-triplet-image-{p}.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
    print('profiles',len(result),'covered irreps',sum(len(w) for _,m,w in result),'elapsed',round(monotonic()-st,1),flush=True)
    print('all metrics',[(v,m,list(w)) for v,m,w in result if all(s=='H' for s,q in v)],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

