"""Restrict one or two prescribed oscillator vacancies before testing the remaining leg parities."""
from ward_frame_search import *
from bosonic_ward_overlap import frame
def comp_fixed(U,nfix):
    n=len(U);K=basis(U[:,:4],U[:,4:]);m=n-nfix;D=np.arange(1,2**(m-1));sg=np.array([(-1)**i.bit_count() for i in range(2**n)])
    out=[]
    for masks,b in K:
        good=(masks%2**nfix)==1
        B=b[good];w=masks[good]>>nfix
        if len(B)<B.shape[1] or np.linalg.matrix_rank(B)<B.shape[1]:raise ValueError('projection not injective')
        B=np.linalg.qr(B,mode='reduced')[0];C=B.conj().T[None,:,:]@(sg[D[:,None]&w][:,:,None]*B[None,:,:]);out.append(C)
    return out
def fixed_score(U,fix):
    C=comp_fixed(U,fix);return float(sum(np.max([np.max(abs(np.linalg.eigvalsh(c)),axis=1) for c in C],axis=0)**8))
if __name__=='__main__':
    import ward_frame_search as S
    n,f,ss=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]);S.score=lambda U:fixed_score(U,f)
    S.ROOT=ROOT
    rng=np.random.default_rng(ss);U=np.linalg.qr(rng.standard_normal((n,n)))[0]
    path=ROOT/('ward-frame-'+str(n)+'-fixed-'+str(f)+'.json')
    if '--continue' in sys.argv and path.exists():U=np.array(json.loads(path.read_bytes())['frame'])
    v=S.score(U);steps=int(sys.argv[4]);print('initial',v,flush=True)
    for j in range(steps):
        i,k=rng.choice(n,2,replace=False);th=rng.normal()*[.14,.06,.025,.009][j*4//steps];c,s=math.cos(th),math.sin(th)
        T=U.copy();T[i]=c*U[i]+s*U[k];T[k]=-s*U[i]+c*U[k];w=S.score(T)
        if w<v:v=w;U=T
        if j%250==249:print(j+1,v,flush=True)
        if v<.91:break
    if '--save' in sys.argv:path.write_text(json.dumps(dict(frame=U.tolist(),sum_eighth=v,fixed=f))+'\n',encoding='ascii')
    print('final',v)

