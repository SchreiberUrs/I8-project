"""Momentum-weighted five-Gram sum at a regular chiral four-plane ordinary fixture."""
from sixth_jet_gram import *
from random import Random
def run(save):
    src=ROOT/'scalar-ogr-sampling.json';raw=json.loads(src.read_bytes())['rows'];out=[]
    for n in (6,7,8,9):
        ar=next(a for a in raw if a['n']==n);st,g,t,*_=ar['sites'][0];L,sg=next((a,s) for tt,a,s in orbit(n,st,g) if tt==t)
        N,k=nmod_mat(L.tolist(),P).nullspace();B=np.array(N.tolist(),np.int64)[:,:k].T;rng=Random(78946+n);samples=[]
        for rep in range(8):
            R=np.array([[rng.randrange(1,P) for _ in range(k)] for j in range(2)],np.int64)@B%P
            Z=np.stack([a*b%P for a in L for b in R])
            assert not np.any(Z.sum(axis=1)%P) and nmod_mat(Z.tolist(),P).rank()==4
            def brackets(A):return (A[0,:,None]*A[1,None,:]-A[1,:,None]*A[0,None,:])%P
            G=brackets(L)*brackets(R)%P
            if not regular(G):continue
            Y=np.array([rng.randrange(1,P) for i in range(n-1)],np.int64);Y=np.append(Y,-sum(Y))%P
            H=np.vstack((Z,Y));sum0=0
            for I in combinations(range(n),5):
                ii=list(I);det=int(nmod_mat(H[:,ii].tolist(),P).det());inv=int(G[np.ix_(ii,ii)].sum())
                sum0=(sum0+det**2*inv)%P
            samples.append(sum0)
        assert samples and (n>=8 or not any(samples)),(n,samples)
        print(n,samples,flush=True);out.append([n,samples])
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src)},prime=P,rows=out)
    if save:(ROOT/'quadratic-gram-symbol.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
