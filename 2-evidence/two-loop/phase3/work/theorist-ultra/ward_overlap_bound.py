"""Dimension-reduced moment upper bounds on the off-diagonal norm of the parity Gram operator."""
from bosonic_ward_overlap import *
from itertools import combinations_with_replacement
def one(n,seed,deep):
    E=basis(*frame(n,seed));D=np.arange(1,2**(n-1));sg=np.asarray([(-1)**i.bit_count() for i in range(2**n)])
    C=[];V=[]
    for m,b in E[:(n-4)//2+1]:
        c=b.conj().T[None,:,:]@(sg[D[:,None]&m][:,:,None]*b[None,:,:]);C.append(c);V.append(np.max(abs(np.linalg.eigvalsh(c)),axis=1))
    nu=np.max(V,axis=0);sq=[c@c for c in C];print(seed,'direct',sum(nu**8),flush=True)
    for i,c in enumerate(sq):
        H=np.einsum('d,dij->ij',nu**6,c);print('one',i,np.linalg.eigvalsh(H)[-1],flush=True)
    if deep:
        for i,j in combinations_with_replacement(range(len(C)),2):
            u,d=sq[i],sq[j];dim=u.shape[1]*d.shape[1]
            H=np.einsum('dab,dcd->',u,d) if False else np.einsum('v,vab,vcd->acbd',nu**4,u,d).reshape(dim,dim)
            print('two',i,j,np.linalg.eigvalsh(H)[-1],flush=True)
if __name__=='__main__':one(int(sys.argv[1]),int(sys.argv[2]),'--deep' in sys.argv)

