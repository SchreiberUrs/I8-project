"""Perturb the six spatial weights to test the inconclusive six-flavour representation blocks."""
from ward_simplex_representations import *
def calc_asym(a,b,k,p,f=6):
    d=(2*a+3)*(2*b+1)*(a-b+1)*(a+b+2)//6;N=d+3;root=next(i for i in range(2,p) if pow(i,3,p)==p-1 and pow(i,2,p)!=1)
    q=np.array([1,2,0,-1,3,4],np.int64);qnorm=int(q@q);O=(qnorm*np.eye(6,dtype=np.int64)-2*q[:,None]*q[None,:]);e=O@np.ones(6,np.int64);h0=int(e@e)
    assert h0==6*qnorm*qnorm
    left=flags(N,p,5157,root)@O.T%p;right=flags(N,p,6769,root)@O.T%p
    P=np.array([pow(x,a-b,p) for x in range(p)],np.int64);Q=np.array([pow(x,b,p) for x in range(p)],np.int64);M=np.zeros((2,N,N),np.int64)
    for m in range(63):
        ix=[i for i in range(6) if not m>>i&1];s=int(e[ix]@e[ix]);c=pow(s*pow(h0,-1,p)%p,f,p)
        g=-right.copy();g[:,:,ix]+=2*(right[:,:,ix]-(((right[:,:,ix]@e[ix])*pow(s,-1,p))%p)[:,:,None]*e[ix]);g%=p
        x=left[:,0]@g[:,0].T%p;y=(x*(left[:,1]@g[:,1].T%p)-(left[:,0]@g[:,1].T%p)*(left[:,1]@g[:,0].T%p))%p
        v=(P[x]*Q[y]%p)*c*(-1)**(m&((1<<k)-1)).bit_count();M[0]+=v;M[1]+=(-1)**m.bit_count()*v
    rr=[int(nmod_mat((x%p).tolist(),p).rank()) for x in M]
    return dict(a=a,b=b,mask_size=k,flavours=f,prime=p,dimension=d,total_ranks=rr,nonuniform_weights=e.tolist())
def main(f,p):
    prior=json.loads((ROOT/f'ward-simplex-{f}-flavours-65521.json').read_bytes());out=[];st=monotonic()
    for k,a,b,_,d in prior['deficits']:
        v=calc_asym(a,b,k,p,f);out.append(v);print(k,a,b,v['total_ranks'],d,'seconds',round(monotonic()-st,1),flush=True)
    if '--save' in sys.argv:(ROOT/f'ward-simplex-{f}-asymmetric-{p}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]))

