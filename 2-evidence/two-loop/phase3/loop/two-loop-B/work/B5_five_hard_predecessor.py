"""The two formal hard-only sextic predecessors and their three-top evaluations."""
from B5_five_hard_sections import *
def pred(z):
    # Normal to the three-row span of constants and the two momenta.
    one=np.ones(len(z),np.int64)
    n=[]
    for i in range(4):
        j,k,l=[u for u in range(4) if u!=i]
        n.append((-1)**i*((z[:,0,k]-z[:,0,j])*(z[:,1,l]-z[:,1,j])-(z[:,0,l]-z[:,0,j])*(z[:,1,k]-z[:,1,j]))%P)
    n=np.column_stack(n);t=np.sum(n*z[:,2],axis=1)%P;n2=n*n%P
    g=np.column_stack((n2.sum(axis=1)**2%P,(n2*n2).sum(axis=1)%P))
    return t[:,None]**3%P*g%P
def merge(z,fn):
    out=0
    for i,j in combinations(range(z.shape[2]),2):
        rest=[u for u in range(z.shape[2]) if u not in (i,j)]
        f=np.concatenate(((z[:,:,i]+z[:,:,j])[:,:,None],z[:,:,rest]),axis=2)%P
        br=(z[:,0,i]*z[:,1,j]-z[:,0,j]*z[:,1,i])%P
        out=out+(-1)**(i+j)*br[:,None]*fn(f)
    return out%P
def main():
    z=frames(5,20,293);val=merge(z,pred);print_rank('incoming',val)
    assert not np.any(merge(frames(6,12,663),lambda x:merge(x,pred)))
    z0=np.zeros((3,5),np.int64);z0[:2,:3]=[[1,0,-1],[0,1,-1]]
    z0[2]=[0,0,-1,1,0];d=np.zeros_like(z0);d[:2,4]=(1,2);d[:2,2]=(-1,-2)
    vals=merge(np.array([(z0+t*d)%P for t in range(17)]),pred);pol=stencil()@vals%P
    print('first and second quartic generator, 3330 Taylor',pol[3].tolist(),'orders',[i for i,y in enumerate(pol) if np.any(y)],flush=True)
    assert not np.any(pol[:3]) and np.any(pol[3])
    # All nonzero brackets leave the zero high leg untouched. On that corner
    # its remaining normal is proportional to (1,1,1,-3).
    assert not np.any((7*pol[:,0]-12*pol[:,1])%P)
if __name__=='__main__':main()
