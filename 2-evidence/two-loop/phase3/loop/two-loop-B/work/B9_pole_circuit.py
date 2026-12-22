"""Exact finite ordinary-primitive and one-degeneration coset coordinates. Includes genuine field tests."""
from B9_weighted_contact import G,PACK,W,Q,ZipFile
from math import prod
from itertools import combinations,permutations
from pathlib import Path
from hashlib import sha256
import json
from flint import fmpq_mat,fmpq_poly
def pm(A):return fmpq_mat([[str(q) for q in r] for r in A])
def choose(A,indices):
    return pm([[A[i,j] for j in range(A.ncols())] for i in indices]) if indices else fmpq_mat(0,A.ncols())
def all_pivots(A):
    R,k=A.transpose().rref()
    return [next(j for j in range(R.ncols()) if R[i,j]) for i in range(k)]
def determinant_coset(M,N,o):
    """Return lexicographic representative: exact source, then first independent pole entries zero."""
    assert M.nrows()==o.nrows() and o.ncols()==1 and M.ncols()==N.ncols()
    p=M.ncols()
    I=fmpq_mat([[int(i==j) for j in range(p)] for i in range(p)])
    rows=M.tolist()+N.tolist()+I.tolist()
    K=pm(rows);ix=all_pivots(K);assert len(ix)==p
    chosen=choose(K,ix);y=pm([[o[i,0] if i<M.nrows() else 0] for i in ix])
    c=chosen.solve(y)
    assert M*c==o
    z=N*c
    den=chosen.det()
    def border(row):
        return pm([list(r)+[t] for r,t in zip(chosen.tolist(),y.entries())]+[list(row)+[0]]).det()
    assert all(-border(r)==den*z[j,0] for j,r in enumerate(N.tolist()))
    return c,z,ix
def perm_sign(p):return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])
def inner(x,y):
    return sum(x[i]*y[5+i]+x[5+i]*y[i] for i in range(5))+x[10]*y[10]
def e(j):return tuple(int(i==j) for i in range(11))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def xyz(x):return {i:a for i,a in enumerate(x) if a}
def slash(x,spin):
    return G['spinadd'](*[(v,G['gamma'](a,spin)) for a,v in enumerate(x) if v])
def physical_pole():
    q,w1,w2,w3=[add(e(j),e(j+5)) for j in range(4)];nn=e(10);u=e(9);s=add(e(4),u)
    assert inner(q,q)==2 and all(not inner(q,t) for t in (w1,w2,w3,nn,u,s))
    trace=inner(u,u)-Q(inner(u,s)**2,inner(s,s));assert trace==-Q(1,2)
    flux={0:1}
    X=G['formwed_vec']
    for v in (w3,w2,w1,q):flux=X(xyz(v),flux)
    # G uses the Clifford-dual convention on its four-form. Check the anticommuting vector formula independently.
    sharp=tuple(list(q[5:10])+list(q[:5])+[q[10]])
    check=lambda i,v: G['bil']({i:1},v)
    good=None
    for i in range(32):
        for j in range(32):
            if (i^j)&16==0:continue
            def bil(a,b):
                spin=slash(q,{b:1});spin=G['slash'](flux,spin)
                return check(a,slash(q,spin))
            k=bil(i,j)
            if k:
                b=bil(j,i);assert b==-k
                t={j:1}
                for v in (q,w3,w2,w1,q,q):t=slash(v,t)
                assert check(i,t)==k
                good=(i,j,k-b);break
        if good:break
    i,j,spin=good
    pair=inner(q,q)**2*(inner(w1,w1)*inner(w2,w2)-inner(w1,w2)**2)
    pole=trace*15*pair**3*inner(q,q)**2*spin
    # All ten metric momenta: nine q's, last -9q. One u u and nine neutral n2 n2 tensors.
    scalar=trace*(90*inner(q,q))**10
    return dict(pair=str(pair),spin_masks=(i,j),antisymmetric_spin=str(spin),mixed_pole=str(pole),
                all_scalar_pole=str(scalar),normal_scalar_trace=str(trace))
def main():
    with ZipFile(PACK) as z:source=json.loads(z.read('d9-mixed-result.json'))
    A=Q(source['physical_value'])
    row=W/'B9-weighted-fixed.json';charged=W/'B9-weighted-contact.json'
    y=Q(json.loads(charged.read_bytes())['weight_sum'])
    obs=physical_pole();b=Q(obs['mixed_pole']);t=Q(obs['all_scalar_pole'])
    M=pm([[y,2*y,0]]);N=pm([[0,0,0],[t,-t,0],[b,2*b,0]])
    o=pm([[A]]);c,p,ix=determinant_coset(M,N,o)
    assert p==pm([[0],[0],[A*b/y]])
    out=W/'B9-pole-circuit.json'
    out.write_text(json.dumps(dict(raw_fixture=obs,retained_columns=['mixed + scalar','2 mixed - scalar','ambient scalar'],
        component_rows=['identically zero','all scalar simple pole','mixed simple pole'],
        source=str(A),mixed_boundary=str(y),chosen=ix,c=list(map(str,c.entries())),z=list(map(str,p.entries())),
        ranks=[M.rank(),N.rank(),pm(M.tolist()+N.tolist()).rank()],inputs={a.name:sha256(a.read_bytes()).hexdigest()
            for a in (Path(__file__),PACK,charged,row,W/'B9-zero-recoil.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(obs,'ranks',M.rank(),N.rank(),'pole mod1009',(int(p[2,0].numerator)*pow(int(p[2,0].denominator),-1,1009))%1009,
          sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
