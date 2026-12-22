"""Six-wave Gram return for any compatible right-hand side, with a fixed tail gauge."""
import json,sys
from pathlib import Path
from hashlib import sha256
from fractions import Fraction
from functools import cache
from B5_soft_tate_weights import nmod_mat
from flint import fmpq_mat
W=Path(__file__).resolve().parent
ARC=W.parents[2]/'work/two-loop/chi9-seven'
P=1009
@cache
def residue(x):
    q=Fraction(x)
    return q.numerator*pow(q.denominator,-1,P)%P
def run(path=None):
    h=ARC/'SEXTIC-HOMOGENEOUS-KERNEL.json';ref=json.loads(h.read_bytes())
    matrix=[];groups=[];sources=[h,ARC/'REBUILD-SEXTIC-KERNEL.py',ARC/'work/gx/five_complete_jets.py',ARC/'work/sextic-kernel/operators.json']
    for s,d in ref['frames']:
        f=ARC/f'work/sextic-kernel/frame-{s}-d{d}.json';sources.append(f)
        block=json.loads(f.read_bytes());r=block['rows']
        assert (s,d)==(block['seed'],block['degree'])
        groups.append(dict(seed=s,degree=d,offset=len(matrix),length=len(r)));matrix+=r
    piv=[j for j in range(139) if j not in ref['free_columns']]
    assert len(piv)==131 and len(matrix)==1918
    T=nmod_mat([[residue(row[j]) for j in piv] for row in matrix],P).transpose()
    rr,rank=T.rref();assert rank==131
    selected=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(rank)]
    sq=fmpq_mat([[matrix[k][j] for j in piv] for k in selected])
    A=fmpq_mat([r[:139] for r in matrix]);K=fmpq_mat(ref['kernel']).transpose()
    assert A*K==fmpq_mat(1918,8)
    def solve(b):
        assert len(b)==1918
        c=sq.solve(fmpq_mat([[b[i]] for i in selected]))
        v=fmpq_mat(139,1)
        for i,j in enumerate(piv):v[j,0]=c[i,0]
        if A*v!=fmpq_mat([[x] for x in b]):raise ValueError('RHS fails exact Gram return on the complete 1918 rows.')
        return [str(v[i,0]) for i in range(139)]
    gx=solve([q[-1] for q in matrix])
    f=ARC/'work/gx/five-gram-solution.json';sources.append(f);record=json.loads(f.read_bytes())
    published=['0']*139
    for j,x in zip(record['columns'],record['solution']):published[j]=x
    assert fmpq_mat([gx])==fmpq_mat([published])
    if path:
        b=json.loads(Path(path).read_bytes());print(json.dumps(solve(b)));return
    certificate=dict(row_order=groups,free_columns=ref['free_columns'],pivot_columns=piv,pivot_rows=selected,
        minor_mod_1009=int(nmod_mat([[residue(matrix[k][j]) for j in piv] for k in selected],P).det()),
        GX_verified=True,inputs={str(p):sha256(p.read_bytes()).hexdigest() for p in sources})
    (W/'B6-six-tail-system.json').write_text(json.dumps(certificate,indent=1)+'\n')
    print(len(matrix),len(selected),certificate['minor_mod_1009'],len(sources),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
