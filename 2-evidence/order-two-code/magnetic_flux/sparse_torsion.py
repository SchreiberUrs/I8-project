"""Exact equivariant torsion inverse with sparse columns and a small kernel.

For the map from vector degree >2 the preceding Koszul image spans the
kernel. The rank computation proves this equality again on the chosen
weight. A particular solution followed by orthogonal projection gives
the same compact section as torsion_section.solve.
"""
from collections import defaultdict
from torsion_section import Q, M, fmpq, basis, norm, quad

def fq(v):
    if isinstance(v,Q):
        return fmpq(v.numerator,v.denominator)
    return fmpq(v)

def column(A,S):
    for j,a in enumerate(A):
        for t,c in quad((a,)).items():
            yield (A[:j]+A[j+1:],tuple(sorted(S+t))),fq((-1)**j*c)

def insert(pivots, row, rhs):
    while row:
        j=min(row);c=row.pop(j)
        if j not in pivots:
            pivots[j]=({i:v/c for i,v in row.items()},rhs/c)
            return True
        other,d=pivots[j];rhs-=c*d
        for i,v in other.items():
            t=row.get(i,0)-c*v
            if t:row[i]=t
            elif i in row:del row[i]
    if rhs:raise ValueError('inconsistent torsion residual')
    return False

def system(raw):
    rows=defaultdict(dict)
    for j,(A,S) in enumerate(raw):
        for coord,v in column(A,S):
            rows[coord][j]=v
    return rows

def kernel_columns(p,q,w,raw):
    target={v:j for j,v in enumerate(raw)};pivots={};columns=[]
    for A,S in basis(p+2,q-4,w) if q>=4 and p<=9 else []:
        v={target[t]:v for t,v in column(A,S)}
        if insert(pivots,v.copy(),fmpq(0)):columns.append(v)
    return pivots,columns

def inverse(p,q,w,Y):
    if p<2:raise ValueError('source vector degree must exceed two')
    raw=basis(p+1,q-2,w);rows=system(raw)
    if not set(Y)<=set(rows):raise ValueError('residual on structural zero rows')
    fixed,kernel=kernel_columns(p,q,w,raw)
    piv={};required=len(raw)-len(fixed)
    for t,equation in sorted(rows.items(),key=lambda it:len(it[1])):
        insert(piv,{i:v for i,v in equation.items() if i not in fixed},fq(Y.get(t,0)))
        if len(piv)==required:break
    if len(piv)!=required:raise ArithmeticError('preceding image did not span kernel')
    x=[fmpq(0)]*len(raw)
    for j in sorted(piv,reverse=True):
        coeff,rhs=piv[j]
        x[j]=rhs-sum((v*x[i] for i,v in coeff.items()),fmpq(0))
    # B^t N B on a basis B for ker D; all norms are in source coordinates.
    if kernel:
        normals=[fq(norm(A,S)) for A,S in raw]
        G=M(len(kernel),len(kernel));rhs=M(len(kernel),1)
        for i,v in enumerate(kernel):
            wt={j:c*normals[j] for j,c in v.items()}
            rhs[i,0]=sum((c*x[j] for j,c in wt.items()),fmpq(0))
            for k in range(i+1):
                uv=kernel[k]
                G[i,k]=G[k,i]=sum((c*uv.get(j,0) for j,c in wt.items()),fmpq(0))
        z=G.solve(rhs)
        for i,v in enumerate(kernel):
            for j,c in v.items():x[j]-=c*z[i,0]
        for v in kernel:
            if sum((c*normals[j]*x[j] for j,c in v.items()),fmpq(0)):
                raise ArithmeticError('orthogonality residual')
    for t,equation in rows.items():
        if sum((c*x[j] for j,c in equation.items()),fmpq(0))!=fq(Y.get(t,0)):
            raise ArithmeticError(('torsion equation',t))
    ans={t:Q(str(x[i])) for i,t in enumerate(raw) if x[i]}
    return ans,dict(target=len(basis(p,q,w)),nonempty_rows=len(rows),source=len(raw),
                    rank=len(piv),kernel=len(kernel),nonzero_solution=len(ans))
