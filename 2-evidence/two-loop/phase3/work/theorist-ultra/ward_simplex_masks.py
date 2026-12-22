"""Every residual parity orbit, using the two cyclic subgroups preserving its marked coordinate set."""
from ward_simplex_representations import *
from itertools import product
def calc_mask(a,b,k,p,extra=13,flavours=8):
    d=(2*a+3)*(2*b+1)*(a-b+1)*(a+b+2)//6;n1=k;n2=6-k;order=n1*n2;N=min(d,(d+order-1)//order+extra)
    def omega(l):
        return next(x for x in range(1,p) if pow(x,l,p)==1 and all(pow(x,i,p)!=1 for i in range(1,l)))
    root=omega(6);w1,w2=omega(n1),omega(n2);left=flags(N,p,3317,root);right=flags(N,p,5713,root)
    P=np.array([pow(x,a-b,p) for x in range(p)],np.int64);Q=np.array([pow(x,b,p) for x in range(p)],np.int64)
    z=[];sh=list(product(range(n1),range(n2)));inv=pow(6,-1,p)
    for j,l in sh:
        g=np.concatenate([np.roll(right[:,:,:k],j,axis=2),np.roll(right[:,:,k:],l,axis=2)],axis=2);sums=np.zeros((2,N,N),np.int64)
        for mask in range(63):
            ix=[i for i in range(6) if not mask>>i&1];s=len(ix)
            h=-g.copy();h[:,:,ix]+=2*(g[:,:,ix]-((g[:,:,ix].sum(axis=2)*pow(s,-1,p))%p)[:,:,None]);h%=p;x=left[:,0]@h[:,0].T%p
            if b:y=(x*(left[:,1]@h[:,1].T%p)-(left[:,0]@h[:,1].T%p)*(left[:,1]@h[:,0].T%p))%p
            else:y=np.zeros_like(x)
            val=P[x]*Q[y]%p*(pow(s*inv%p,flavours,p)*(-1)**(mask&((1<<k)-1)).bit_count());sums[0]+=val;sums[1]+=(-1)**mask.bit_count()*val
        z.append(sums%p)
    ranks=[]
    for t in (0,1):
        v=[]
        for i,m in sh:
            G=sum(g[t]*(pow(w1,(-i*j)%n1,p)*pow(w2,(-m*l)%n2,p)%p) for g,(j,l) in zip(z,sh))%p
            v.append(int(nmod_mat(G.tolist(),p).rank()))
        ranks.append(v)
    return dict(weight=[a,b],mask_size=k,dimension=d,projected_group_orders=[n1,n2],sample_count=N,rank_blocks=ranks,total_ranks=list(map(sum,ranks)))
def run(p,save):
    f=ROOT/('ward-simplex-masks-'+str(p)+'.json');z=json.loads(f.read_bytes()) if f.exists() else {};st=monotonic()
    for k in (1,2,3):
        for a in range(9):
            for b in range(a+1):
                tag=str([k,a,b])
                if tag in z:continue
                v=calc_mask(a,b,k,p);z[tag]=v
                if save:f.write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
                if min(v['total_ranks'])!=v['dimension']:print('deficit',tag,v['total_ranks'],v['dimension'],flush=True)
            print('parity subset',k,'through weight',a,'elapsed',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)


