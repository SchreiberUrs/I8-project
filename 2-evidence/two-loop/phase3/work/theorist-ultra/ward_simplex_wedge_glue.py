"""Exact parity-slice elimination for an extra exterior factor killed by wedge with e."""
from ward_simplex_neighbours import *
from functools import lru_cache


class WedgeGlue:
    def __init__(self,p):
        self.p=p
        with np.load(ROOT/f'ward-simplex-top-kernels-{p}.npz') as data:
            self.bases=[data[str(i)].copy() for i in range(64)]

    @lru_cache(None)
    def single(self,degree,chi):
        faces=[m for m in range(64) if m.bit_count()==degree]
        sizes=[self.bases[chi^m].shape[1] for m in faces]
        cut=np.cumsum([0]+sizes);width=int(cut[-1])
        offsets={m:slice(cut[j],cut[j+1]) for j,m in enumerate(faces)}
        equations=[]
        for larger in range(64):
            if larger.bit_count()!=degree+1:continue
            # Only a subset of the exact zero equations is needed to certify injectivity.
            h=sum(sizes[j] for j,m in enumerate(faces) if m&larger==m)
            block=np.zeros((min(h+8,455),width),np.int64)
            for i in range(6):
                if not larger>>i&1:continue
                m=larger^(1<<i)
                sign=(-1)**(m&((1<<i)-1)).bit_count()
                block[:,offsets[m]]=sign*self.bases[chi^m][:len(block),:]
            equations.append(block%self.p)
        if equations:
            mat=nmod_mat(np.vstack(equations).tolist(),self.p)
            kernel,n=mat.nullspace()
            coeff=np.array(kernel.tolist(),np.int64)[:,:n]
        else:
            n=width;coeff=np.eye(width,dtype=np.int64)
        return {m:self.bases[chi^m]@coeff[offsets[m]]%self.p for m in faces},width,int(n)

def main(p,save):
    glue=WedgeGlue(p);st=monotonic()
    tests=[]
    for d in range(1,7):
        tests.append([list(glue.single(d,(1<<k)-1)[1:]) for k in range(7)])
        print('spatial degree',d,'kernel dims',[x[1] for x in tests[-1]],'elapsed',round(monotonic()-st,1),flush=True)
    receipt=dict(prime=p,degree_by_character_size_width_and_kernel=tests,
                 source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                 cache_sha256=hashlib.sha256((ROOT/f'ward-simplex-top-kernels-{p}.npz').read_bytes()).hexdigest())
    if save:(ROOT/f'ward-simplex-wedge-{p}.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main(int(sys.argv[1]),'--save' in sys.argv)

