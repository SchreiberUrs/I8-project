"""Test simultaneous kernels of the six-flavour top representation at all spatial parity characters."""
from ward_simplex_representations import *
import hashlib


def top_kernels(p):
    d = 455
    root = next(x for x in range(2,p) if pow(x,3,p)==p-1 and pow(x,2,p)!=1)
    left = flags(d,p,8157,root)
    right = flags(d,p,9769,root)
    powers = np.array([pow(x,6,p) for x in range(p)],dtype=np.int64)
    transforms = np.zeros((64,d,d),dtype=np.int64)
    for mask in range(63):
        sites=[i for i in range(6) if not mask>>i&1]
        s=len(sites)
        g=-right.copy()
        mean=(right[:,:,sites].sum(axis=2)*pow(s,-1,p))%p
        g[:,:,sites]+=2*(right[:,:,sites]-mean[:,:,None])
        g%=p
        det=((left[:,0]@g[:,0].T%p)*(left[:,1]@g[:,1].T%p)
             -(left[:,1]@g[:,0].T%p)*(left[:,0]@g[:,1].T%p))%p
        transforms[mask]=powers[det]*pow(s*pow(6,-1,p)%p,6,p)%p
    assert nmod_mat(transforms[0].tolist(),p).rank()==d
    for bit in range(6):
        step=1<<bit
        for start in range(0,64,2*step):
            low=transforms[start:start+step].copy()
            high=transforms[start+step:start+2*step]
            transforms[start:start+step]=(low+high)%p
            high[:]=(low-high)%p
    bases=[]
    for matrix in transforms:
        kernel,n=nmod_mat(matrix.tolist(),p).nullspace()
        bases.append(np.array(kernel.tolist(),np.int64)[:,:n].copy())
    return bases


def main(p,save):
    st=monotonic()
    cache=ROOT/f'ward-simplex-top-kernels-{p}.npz'
    if cache.exists() and '--rebuild' not in sys.argv:
        with np.load(cache) as data:bases=[data[str(i)] for i in range(64)]
    else:
        bases=top_kernels(p)
        if save:np.savez_compressed(cache,**{str(i):v for i,v in enumerate(bases)})
    tests=[]
    for k in range(7):
        centre=(1<<k)-1
        for h in range(k+1):
            for j in range(7-k):
                indexes=list(range(h))+list(range(k,k+j))
                if not indexes:continue
                a=np.column_stack([bases[centre^(1<<i)] for i in indexes])
                rank=int(nmod_mat(a.tolist(),p).rank())
                tests.append([k,h,j,a.shape[1],rank])
    record=dict(prime=p,dimension=455,kernel_dimensions=[b.shape[1] for b in bases],
                neighbour_subset_tests=tests,deficits=[v for v in tests if v[-1]!=v[-2]],
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                flag_input_sha256=hashlib.sha256((ROOT/'ward_simplex_representations.py').read_bytes()).hexdigest())
    if save:
        record['cache_sha256']=hashlib.sha256(cache.read_bytes()).hexdigest()
        (ROOT/f'ward-simplex-top-neighbours-{p}.json').write_text(json.dumps(record,indent=2)+'\n',encoding='ascii')
    print('kernel dimensions by weight',[bases[(1<<k)-1].shape[1] for k in range(7)])
    print('all six', [v for v in tests if sum(v[1:3])==6])
    print('deficits',len(record['deficits']),'of',len(tests),'elapsed',round(monotonic()-st,1))
if __name__=='__main__':main(int(sys.argv[1]),'--save' in sys.argv)

