"""First raised high slot of 3330 with the k=0 vacuum shifted; exact norm and return."""
from B6_compact_3321 import geometry
from A0010_3210_primitive import wedge,star,side
from collections import Counter
from itertools import combinations
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from flint import fmpq_mat,fmpz_mat
import numpy as np,json
W=Path(__file__).resolve().parent
def vec(f,words):return [f.get(k,0) for k in words]
def words(n):return [sum(1<<k for k in t) for t in combinations(range(8),n)]
def run():
    om,_=geometry();two=words(2);four=words(4);G=np.zeros((7,8,8),int)
    for i,f in enumerate(om):
        for a,b in combinations(range(8),2):
            G[i,a,b]=f.get((1<<a)+(1<<b),0);G[i,b,a]=-G[i,a,b]
    adj=[]
    for i,j in combinations(range(7),2):
        v=G[i]@G[j];assert np.array_equal(v,-v.T)
        adj.append({(1<<a)+(1<<b):int(v[a,b]) for a,b in combinations(range(8),2) if v[a,b]})
    B=fmpz_mat([vec(f,two) for f in adj]);assert B*B.transpose()==4*fmpz_mat(np.eye(21,dtype=int).tolist())
    # Raw physical y-data at t=2 span all first-plane-highest components of F4.
    # They are the 7+35 slice of the transverse screen C3.
    coeff=[wedge(v,b) for v in om for b in adj]
    U=fmpq_mat([vec(v,four) for v in coeff]).transpose();assert U.rank()==42
    # At t=2 the first normal derivative of a forbidden Cartan vector gives
    # (e_i tensor b, Omega_i wedge b). The old degree-two screen basis b
    # has orthogonal squared length four. Thus the seven z components of a
    # true four-form satisfy z_i=-B^t U_i^t y/4, after removal of graviton.
    L=(U*U.transpose())/4
    # The two other physical high bottoms are the Hodge duals of adj2. Their
    # eight-charge norm has coefficient on y equal to the adj2×adj2 wedge,
    # up to ONE common sign for both even-degree velocity channels.
    F=fmpq_mat([vec(wedge(a,b),four) for a,b in combinations_with_repeat(adj)]);T=F*U;V=-(F*L*U)
    # Both the Hodge star on the combined four common holes and the pairing
    # with the final eight-volume occur once, hence cancel on this even degree.
    i,j=next((i,j) for i in range(T.nrows()) for j in range(T.ncols()) if T[i,j])
    witness=[i,j,str(T[i,j]),str(V[i,j])];lam=-V[i,j]/T[i,j];assert lam and V==-lam*T
    assert T.rank()==35
    # Distinct triple provides an independent positive norm for each 35 direction.
    triples=[wedge(om[i],adj[list(combinations(range(7),2)).index((j,k))]) for i,j,k in combinations(range(7),3)]
    E=fmpq_mat([vec(g,four) for g in triples]).transpose();assert E.rank()==35 and L*E==lam*E
    top=(1<<24)-1
    data=[[-1,top<<8,'1']]
    for i in range(7):
        for h,c in star(om[i]).items():
            hi=h+(255<<8)+(255<<16);data.append([i,hi<<8,str(c/lam)])
    inputs=[Path(__file__),W/'A0010_3210_primitive.py',W/'B6_homotopy.py']
    doc=dict(slot_order='shifted k0, raised k3, unraised k3, unraised k3; compact real octonion coordinates in every slot and common ghost',
        labelled_joint_high_even=2,norm_rank=1,physical_H1=1,bottom_y_dimension=42,incoming_nonzero_pair_shape=[T.nrows(),T.ncols()],incoming_vectors_rank=T.rank(),
        norm_ratio=str(lam),witness=witness,terms=data,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs})
    out=W/'B7-3330-high.json';out.write_text(json.dumps(doc,indent=1)+'\n')
    print('true high-3330',lam,T.rank(),len(data),sha256(out.read_bytes()).hexdigest(),flush=True)
def combinations_with_repeat(x):
    return ((a,b) for i,a in enumerate(x) for b in x[i:])
if __name__=='__main__':run()

