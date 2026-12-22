"""Test the lower-image criterion on the original restricted A12 circuit and genuine held-out released graph directions."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import gzip,json
import numpy as np
from B10_contact_exact import W,PACK,SEP
from B10_normal_trace import fmpq_mat,fmpq
def digest(x):return sha256(x.read_bytes()).hexdigest()
def piv(M):
    R,r=M.rref();return [next(j for j in range(R.ncols()) if R[i,j]) for i in range(r)]
def selector(D,t,order):
    M=fmpq_mat([[D[i,j] for j in range(D.ncols())] for i in order])
    take=piv(M.transpose());rows=[order[i] for i in take]
    g=fmpq_mat([[D[i,j] for j in range(D.ncols())] for i in rows]);cols=piv(g)
    minor=fmpq_mat([[D[i,j] for j in cols] for i in rows])
    y=minor.transpose().solve(fmpq_mat([[t[j]] for j in cols])).transpose()
    assert y*g==fmpq_mat([t])
    return rows,cols,minor,y
def main():
    with ZipFile(PACK) as z:fixed=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
    with ZipFile(SEP) as z:
        loc=json.loads(gzip.decompress(z.read('local-data.json.gz')));cert=json.loads(z.read('gram-affine-matrix-cert.json'))
    root=Path(__file__).resolve().parents[3]/'vendor/Codex/I8-allorder/night-rank4'
    p=root/'gram-common-factor-6.npz';q=root/'gram-affine-ward-6.npz'
    with np.load(p) as z:cm=z['mat']
    with np.load(q) as z:wm=z['mat']
    H=np.vstack((cm,wm))[[int(i) for i in cert['rows']],:]
    L=fmpq_mat(list(loc['parent'])+H.tolist());G=fmpq_mat(loc['binary'])
    A=fmpq_mat([[int(v) for v in fixed['raw_integer_covector']]])
    rel=fmpq_mat([[v] for v in fixed['reference_coordinates']]);mixed=fmpq_mat([[int(v)] for v in fixed['mixed_numerators']])/fixed['mixed_denominator']
    raw=(A*G).entries();upper=(A*mixed)[0,0];c=(A*(mixed-G*rel))[0,0]
    rw=L*rel;subcols=list(map(int,cert['cols'][::40]));r=L.nrows()
    M=fmpq_mat([[L[i,j] for j in subcols]+[rw[i,0]] for i in range(r)])
    t=[raw[j] for j in subcols]+[upper-c]
    cuts=[selector(M,t,list(range(r))),selector(M,t,list(range(r-1,-1,-1)))]
    def lower(v,cut):
        I,J,T,y=cut
        return (y*fmpq_mat([[v[i,0]] for i in I]))[0,0]
    def evalcol(Lv,up,cut):return (up-lower(Lv,cut))/c
    alpha=[fmpq(3*j-7,j+1) for j in range(len(subcols))]+[fmpq(-2,3)]
    x=fmpq_mat([[s] for s in alpha]);lv=M*x;up=(fmpq_mat([t])*x)[0,0]+alpha[-1]*c
    inside=[str(evalcol(lv,up,cut)) for cut in cuts];assert inside==['-2/3']*2
    first=None
    for j in range(L.ncols()):
        if j in subcols:continue
        v=fmpq_mat([[L[i,j]] for i in range(r)])
        I,J,P,y=cuts[0];b=P.solve(fmpq_mat([[v[i,0]] for i in I]))
        C=fmpq_mat([[M[i,k] for k in J] for i in range(r)])
        res=v-C*b
        if not any(res.entries()):continue
        i=next(k for k in range(r) if res[k,0])
        # A left-null functional with a genuine nonzero outside value. It can be
        # added to every calibrated solution with arbitrary rational coefficient.
        wt=P.transpose().solve(fmpq_mat([[M[i,k]] for k in J])).transpose()
        DI=fmpq_mat([[M[z,k] for k in range(M.ncols())] for z in I])
        assert wt*DI==fmpq_mat([[M[i,k] for k in range(M.ncols())]])
        zz=v[i,0]-(wt*fmpq_mat([[v[z,0]] for z in I]))[0,0];assert zz==res[i,0] and zz
        values=[str(evalcol(v,raw[j],cut)) for cut in cuts]
        first=dict(held_out_original_direction=j,separating_lower_row=i,left_null_value=str(zz),
          two_ordered_subproblem_reads=values,subproblem_read_after_adding_left_null=str(evalcol(v,raw[j],cuts[0])-zz/c))
        if values[0]!=values[1]:break
    assert first
    full=W.parents[1]/'two-loop-A/work/A0012-graph-adjoint.json';release=json.loads(full.read_bytes())
    assert str(c)==fixed['expected_source_value']
    dst=W/'B10-lower-criterion.json';src=(Path(__file__),PACK,SEP,p,q,full,W.parents[1]/'two-loop-A/work/A0012_adjoint_circuit.py')
    dst.write_text(json.dumps(dict(lower_coordinates=r,restricted_directions=subcols,exact_rank=len(cuts[0][0]),
       positive_membership_supplied_scalar='-2/3',reconstructed_with_two_calibrations=inside,
       witness_on_restricted_model=first,all_released_graph_directions=L.ncols(),
       normalization_sha256=sha256(str(c).encode()).hexdigest(),inputs={s.name:digest(s) for s in src}),indent=2)+'\n',encoding='utf-8')
    print('shape',r,len(subcols)+1,'rank',len(cuts[0][0]),'inside',inside,'excluded direction',first['held_out_original_direction'],
      'two reads distinct',first['two_ordered_subproblem_reads'][0]!=first['two_ordered_subproblem_reads'][1],digest(dst),flush=True)
if __name__=='__main__':
    main()

