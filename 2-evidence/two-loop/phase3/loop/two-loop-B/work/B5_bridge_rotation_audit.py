"""Four-span charge selection in the actual chiral two- and four-Lorentz bridge contacts."""
from itertools import permutations,product
import numpy as np
import B5_raw_fourbridges as D
import B5_fourspan_angular_jet_fixed as J
P=J.P
def main():
    raw,_=J.frames(89801);l=raw[[0,1,13,12]]
    O=np.array(D.K.J4,dtype=np.int64);per=D.perm_indices()([3,0,5,2,6,1,4])
    flags={}
    for i in range(3):
        ord=[i]+[j for j in range(3) if j!=i]
        for e in product((1,-1),repeat=3):
            rows=[2+h if s==1 else 9+h for h,s in zip(ord,e)]
            z=np.vstack((l,raw[rows])); assert len(z)==7
            charge=sum(x*y for x,y in zip(e,(2,1,1)))
            v=D.tensor(l,z,(0,4,6)).astype(np.int64);ts=[a.astype(np.int64) for a in D.tensors(l,z)]
            flags[tuple(rows)]=charge,v,ts
    bins={}
    for a,(q,x,tx) in flags.items():
        for b,(r,y,ty) in flags.items():
            z=np.einsum('pij,pij->p',x,(O@y@O.T%P)[per])%P
            z4=(np.einsum('pi,pi->p',tx[0],ty[1][per])%P)*(np.einsum('pi,pi->p',tx[2],ty[3][per])%P)%P
            m=bins.setdefault((q,r),[0,0]);m[0]+=int(np.any(z));m[1]+=int(np.any(z4))
    print('nonzero charge pairs',[(k,v) for k,v in sorted(bins.items()) if any(v)],flush=True)
if __name__=='__main__':main()
