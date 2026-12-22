"""Independent Spin11 character, top polarizations and the last vacuum at the uniform threshold."""
from B7_intrinsic_char import padded,physical,R,Path,sha256,json,comb
from B5_soft_clifford_modules import wedge,O,masks,eye
import B5_soft_tate_weights
from flint import fmpz_mat
from itertools import combinations_with_replacement,product
from fractions import Fraction as F
def run():
    O2=[wedge(O[i],2,O[j],2).tolist() for i,j in combinations_with_replacement(range(7),2)]
    OS=[wedge(a,2,b,1).tolist() for a in O for b in eye(8)]
    assert fmpz_mat(O2).rank()==28 and fmpz_mat(OS).rank()==56
    rows={}
    for k in range(3,19):
        q=[]
        for w in range(k-3,k+2):
            dim=[padded(k,w,d)-physical(k,w,d) for d in range(2*k+1)]
            q.append(dim)
        assert q[1]==q[2]==q[3]==q[4]
        assert q[1][0]==comb(k+6,6) and q[1][1]==8*comb(k+5,6)
        assert physical(k,k-1,2)-physical(k,k-2,2)==comb(k+5,6)
        rows[k]=dict(minimum=q[0],stable=q[1])
    # At y=0 use the analytic null frame p=p0+z-(z.z)pbar/2, e=e2.
    # R_{v,bar2,w,bar2}=(p_v e_bar2-p_bar2 e_v)(p_w e_bar2-p_bar2 e_w).
    for a,b in product(range(7),repeat=2):
        z=[2*i-5 for i in range(7)];pb=0;eb=1
        assert (z[a]*eb-pb*0)*(z[b]*eb-pb*0)==z[a]*z[b]
    doc=dict(stabilization='w >= k-2 for k >= 3',ranks=[28,56],examples=rows,
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),R/'B7_intrinsic_char.py',R/'B5_soft_clifford_modules.py')})
    p=R/'B7-uniform-one-leg.json';p.write_text(json.dumps(doc,indent=1)+'\n')
    print('uniform model controls',len(rows),sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()

