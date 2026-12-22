"""Reconstruct the nine physical minimal rows over Q from durable source receipts."""
from A0011_minB import W,read,controls,digest,main as other
from A0010_residual import flags
from A0010_collision import BASE
from A0010_collision_sum import main as collision
from flint import fmpq_mat
from fractions import Fraction as Q
import json
P=65537
def red(v):
    q=Q(str(v));return q.numerator*pow(q.denominator,-1,P)%P
def ordinary(z):
    source=z['values'];assert len(source)==60
    marks=[]
    for j,k in enumerate((4,1,2,3),3):
        p=k%2
        xs=sorted({int(a.split('-')[1]) for a in source if a.startswith(str(j)+'-')})
        assert len(xs)==3-p
        # Solve the coefficient problem itself for all ten columns together.
        A=fmpq_mat([[str(Q(t)**(p+2*i)) for i in range(len(xs))] for t in xs])
        block=[]
        for t in xs:
            rows=[source[f'{j}-{t}-{i}'] for i in range(7) if i!=j]
            assert len({tuple(r['direction']) for r in rows})==1
            assert all(len(r['contact'])==9 and all(len(s)==10 for s in r['inner']) for r in rows)
            raw=[[*map(Q,r['contact']),sum(sum(map(Q,col)) for col in r['inner'])] for r in rows]
            block.append(list(map(str,map(sum,zip(*raw)))))
        row=list(map(str,A.solve(fmpq_mat(block)).tolist()[(k-p)//2]))
        assert row==z['summary'][str(j)];marks.append(list(map(Q,row)))
    c=list(map(sum,zip(*marks)));r=z['result']
    wall=4284*flags(z['flag'])[-1]
    assert (c[0],c[-1],wall)==tuple(Q(r[n]) for n in ('polynomial','inner','wall'))
    assert list(map(str,c[1:-1]))==r['homogeneous'] and c[0]+c[-1]+wall==Q(r['fixed'])
    return [*r['homogeneous'],r['fixed']]
def main():
    controls();paths=[W/f'A0011-3210-ordinary-{i}.json' for i in (4,0,1)]
    b=other();assert b==read(W/'A0011-minB.json')
    col=collision();assert col==read(W/'A0010-collision-sum.json')
    zz=[read(q) for q in paths]
    A=fmpq_mat([flags(z['flag']) for z in zz]+[flags(BASE)])
    assert str(A.det())=='-2796970176000'
    ff=list(map(Q,col['functional']))
    F=fmpq_mat([ordinary(z) for z in zz]+[list(map(str,[-3920*q for q in ff[1:]+ff[:1]]))])
    C=A.solve(F);assert A*C==F
    reduced=read(W/'A0010-residual.json')['coefficient_rows']
    assert [[red(v) for v in r] for r in C.tolist()]==reduced
    a=read(W/'A0010-Q3330.json')
    rows=[a['homogeneous']+[a['fixed_GX']],*[list(map(str,r)) for r in C.tolist()]]
    names=['3330','3210 a','3210 b','3210 c','3210 d']
    for group in ('3111','3321'):
        d=b['B'][group]
        rows.extend([r+[v] for r,v in zip(d['homogeneous'],d['fixed'])])
        names.extend([group+' B0',group+' B1'])
    H=fmpq_mat([r[:8] for r in rows]);full=fmpq_mat(rows);gx=fmpq_mat([[r[-1]] for r in rows])
    v=fmpq_mat([[str(Q(x,504))] for x in (0,12,2,8,0,-5,0,-8)])
    residual=gx-H*v
    rank,aug=H.rank(),full.rank()
    alternate=None;obstruction=None
    if any(residual):
        if rank==aug:
            rr=full.rref()[0];arr=['0']*8
            for row in rr.tolist():
                j=next((j for j,x in enumerate(row[:8]) if x),None)
                if j is not None:arr[j]=str(row[-1])
            assert H*fmpq_mat([[x] for x in arr])==gx;alternate=arr
        else:
            M=fmpq_mat([list(map(str,r))+[str(int(i==j)) for j in range(9)] for i,r in enumerate(full.tolist())])
            rr=M.rref()[0];w=next(r[9:] for r in rr.tolist() if not any(r[:8]) and r[8])
            w=fmpq_mat([w]);assert not any(w*H) and any(w*gx);obstruction=list(map(str,w.tolist()[0]))
    return dict(rows=names,columns=[f'h{i}' for i in range(8)]+['GX'],exact_matrix=rows,
            determining_determinant=str(A.det()),rank_lower=rank,rank_augmented=aug,
            candidate_fill=list(map(str,[r[0] for r in v.tolist()])),
            candidate_residual=list(map(str,[r[0] for r in residual.tolist()])),alternate_sextic_fill=alternate,
            sextic_annihilator=obstruction,sha256={q.name:digest(q) for q in [*paths,W/'A0011_nine.py',W/'A0011-minB.json',
            W/'A0010-Q3330.json',W/'A0010-collision-sum.json',W/'A0010-residual.json']})
if __name__=='__main__':print(json.dumps(main(),indent=2))
