"""Exact first-velocity missing-screen lift for a raised k=1 shifted slot."""
from B6_split_to_unit import read3111,mapped
from B6_unit_3321 import get
from B5_soft_clifford_modules import O,extops,vops,Vwt,packed,masks,eye,B,np
from flint import fmpq_mat
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import json
W=Path(__file__).resolve().parent
def normal_projection():
    # Basis of Q* at its highest engineering slice in V7 ⊗ Λ⁰ plus Λ².
    # The projected first Spin9 raise of y times the lowest Weyl word has
    # precisely the coefficients (normal_i, Omega_i) in this frame.
    C=np.vstack((eye(7),O.T));ops,dx,_=extops(2)
    raw=packed([vops,ops]);assert all(np.array_equal(x@C,C@y) for x,y in zip(raw,vops))
    assert np.array_equal(O.T@vops[0],ops[0]@O.T)
    for q in dx:assert np.array_equal(np.hstack((np.zeros((len(q),7),int),q))@C,q@O.T)
    # Transform the exterior part to the same unit-Fock coefficient words
    # as B6, leaving the transverse index in its split Clifford basis.
    holes=masks(8,2);tab=np.zeros((28,7),int)
    for i,m in enumerate(holes):
        k,s=mapped(m);tab[holes.index(k)]=s*O[:,i]
    A=fmpq_mat(tab.tolist());R=(A.transpose()*A).inv()*A.transpose()
    assert R*A==fmpq_mat(eye(7).tolist())
    return holes,A,R,C
def fmt(q):return str(q)
def run():
    holes,A,R,C=normal_projection();out={};inputs=[Path(__file__),W/'B6_split_to_unit.py',W/'B6_unit_3321.py',W/'B6-3111-split.json',W/'B5_soft_clifford_modules.py',W/'B6_homotopy.py']
    for group,rows in [('3111',read3111()),('3321',get())]:
        variants=[]
        for z in rows:
            blocks=defaultdict(lambda:[0]*28)
            for word,c in z.items():
                low=word&255
                if low.bit_count()==2:blocks[word>>8][holes.index(low)]=c
            corr=[]
            for h,values in sorted(blocks.items()):
                u=fmpq_mat([[v] for v in values]);co=R*u
                assert A*co==u,(group,h)
                for i in range(7):
                    if co[i,0]:corr.append([i,h<<8,fmt(co[i,0])])
            variants.append(dict(y=[[k,v] for k,v in sorted(z.items())],z=corr))
        out[group]=variants
    doc=dict(slot_order='shifted low, high0, high1, high2. Each word has four consecutive bytes in the B6 unit spin frame; the split transverse index is the O-row number.',top_raw_embedding=C.tolist(),groups=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs})
    dest=W/'B7-small-velocity.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print([(g,[(len(v['y']),len(v['z'])) for v in vals]) for g,vals in out.items()],sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
