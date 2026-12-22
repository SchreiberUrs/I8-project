"""Middle-degree matching of the low and high six-wave angular tensors on a three-plane."""
from B9_sextic_three_normal import *
from B9_sextic_angular_rows import cols
def apply_maps(y,gen):
    return [operator_on_vector(gen,v) for v in y]
def equations(images):
    by=defaultdict(dict)
    for j,v in enumerate(images):
        for m,z in v.items():by[m][j]=z
    return list(by.values())
from collections import defaultdict
def main():
    P=W/'B9-sextic-three-normal.json';f=json.loads(P.read_bytes())
    C=json.loads((W/'B9-sextic-transverse-recheck.json').read_bytes())['fibres']
    amb=json.loads((W/'B9-sextic-angular-rows.json').read_bytes())['cases']
    y={}
    for k,m in C.items():
        full=[{int(a):Q(z) for a,z in w.items()} for w in m['vectors']]
        y[k]=[combine({int(i):Q(c) for i,c in v.items()},full) for v in f['extreme_tests'][k]['kernels']]
    eq=[]
    for num,om in enumerate(omega()):
        cr,an=gendata(om)
        vs=[y[k] if num==0 else [vec0(v) for v in y[k]] for k in ('4,2','6,4')]
        eq.extend(equations(apply_maps(vs[0],cr)+apply_maps(vs[1],an)))
    ker=exact_kernel(eq,6)
    assert all(any(v.get(j,0) for j in range(3)) and any(v.get(j,0) for j in range(3,6)) for v in ker)
    out={}
    for o,k in enumerate(('4,2','6,4')):
        vs=[combine({j:v[j+3*o] for j in range(3) if j+3*o in v},y[k]) for v in ker]
        small=cols(vs,C[k]['masks']);test=fmpq_mat(amb[k]['four_rows'])*small
        out[k]=dict(dimension=small.rank(),nonambient_angular_rank=test.rank(),
            reduced_columns=[[str(small[i,j]) for j in range(small.ncols())] for i in range(small.nrows())],
            nonambient=[[str(test[i,j]) for j in range(test.ncols())] for i in range(test.nrows())])
    path=W/'B9-sextic-three-joint.json'
    path.write_text(json.dumps(dict(joint_dimension=len(ker),projections=out,
        kernel=[{str(j):str(v) for j,v in w.items()} for w in ker],
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),P,
                W/'B9_sextic_three_normal.py',W/'B9-sextic-transverse-recheck.json',W/'B9-sextic-angular-rows.json')}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print('joint',len(ker),out,hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
