"""Four-particle global supercharge stabilizer in a rational eleven-dimensional Witt representation."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json
from B8_nine_plane_d9 import W,fmpz_mat
A=W.parents[1]/'two-loop-A'
def mat(p):
    a,b,t=p
    ans=[[0]*32 for _ in range(32)]
    for j in range(32):
        ans[j][j]=2*a*(-1)**j.bit_count()
        if j&1:ans[j^1][j]=4*(b+t)
        else:ans[j^1][j]=b-t
    return fmpz_mat(ans)
def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]-p[2]*q[2]
def stack(*m):
    return fmpz_mat([[x[i,j] for j in range(32)] for x in m for i in range(32)])
def main():
    p=A/'work/A0013-quartic-shape.json';prior=json.loads(p.read_bytes())
    ff=[-Q(q) for q in prior['coefficients_sigma2_5_and_sigma2_2_stu_2']]
    records=[]
    I=fmpz_mat([[int(i==j) for j in range(32)] for i in range(32)])
    for row in prior['checks']:
        ps=row['momenta'];ss=[mat(v) for v in ps]
        assert all(sum(t)==0 for t in zip(*ps))
        assert all(t.rank()==16 and t*t==0*I for t in ss)
        assert all(ss[i]*ss[j]+ss[j]*ss[i]==8*dot(ps[i],ps[j])*I for i,j in combinations(range(4),2))
        ranks=[stack(ss[i],ss[j]).rank() for i,j in combinations(range(4),2)]
        dim=stack(*ss).rank()
        assert dim==32 and all(r==32 or dot(ps[i],ps[j])==0 for r,(i,j) in zip(ranks,combinations(range(4),2)))
        predicted=sum(v*n for v,n in zip(ff,row['basis']))
        assert predicted==-Q(row['value'])
        records.append(dict(s_t_u=row['s_t_u'],single_ranks=[16]*4,diagonal_rank=dim,
           joint_four_wave_Ward_lines=2**(32-dim),remaining_signed_family_prediction=str(predicted)))
    dst=W/'B10-quartic-ward.json'
    inputs=(Path(__file__),p,A/'outbox/REPORT-A-0012.md',W.parent/'outbox/NOTE-B-0009-34.md',
        W.parents[2]/'work/two-loop-strategy/TWO-LOOP-PROOFS.md')
    data=dict(assumptions='full S3 plane BV cochain comparison, matched lower data and ordinary stationary Ward transfer',
       full_positive_spin_coefficients=[0,0],remaining_signed_polynomial=list(map(str,ff)),records=records,
       inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs})
    dst.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    print(len(records),ff,sha256(dst.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
