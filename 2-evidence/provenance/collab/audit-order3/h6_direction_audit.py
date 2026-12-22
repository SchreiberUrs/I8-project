"""Exact parent obstruction and binary pairing for the H6 three-graph witness."""
import hashlib
from h6_minor_audit import *

def run():
    A,K,T,_,_=data()
    F,G=Z(A['parent']),Z(A['binary'])
    loc=Z([[int(i==31)-int(i==32)+int(i==33)] for i in range(787)])
    assert all(K[i,0]==loc[i,0] for i in range(787))
    def constraints(n):
        return Z(np.load(io.BytesIO(blob(RANK,'rank4-input/'+n)))['mat'].tolist())
    W=constraints('gram-affine-ward-6.npz')
    C=constraints('gram-common-factor-6.npz')
    assert W*loc==Z(825,1) and C*loc==Z(140,1)
    dual=Z([list(map(int,get(D2,'d2-source-only-dual.json')['raw_integer_covector']))])
    value=int((dual*G*loc)[0,0])
    # The 364 trace evaluations interpolate each C=0 local tensor uniquely in ker(W,C).
    FK=F*K
    offsets=Q(get(D2,'d2-section-columns.json')['local_scalar_lifts'])
    assert Q(W)*offsets==Q(825,11)
    E=Z(get(D4,'d4-inputs/morning-local-separators.json.gz')['parent'])
    Y=Z(get(D4,'d4-inputs/morning-parent-matrix.json.gz')['n'])
    local_upper=offsets+Q(K)*Q(FK).solve(T-Q(F)*offsets,algorithm='dixon')
    assert Q(dual*G)*local_upper==Q(1,11)
    assert Q(E.transpose()).solve(Q((dual*G*K).transpose()),algorithm='dixon').transpose()*Y==Q(1,419)
    # A second witness: use only the zero common-factor condition and raw nine-leg
    # parent readings. No ten-wave binary or strict read enters the obstruction.
    plane=Q(C)*local_upper
    num,_=plane.numer_denom()
    ker,n=num.nullspace()
    coeff=at(ker,range(11),range(n))
    assert n==2 and plane*coeff==Q(140,2)
    v=Q(E)*Q(FK).solve(T*coeff,algorithm='dixon')
    pr=get(D4,'d4-intersection/parent-image.json.gz')
    piv,cols=pr['rows'],pr['cols']
    rest=sorted(set(range(364))-set(piv))
    def sliceq(A,rows):
        return Q([[A[i,j] for j in range(A.ncols())] for i in rows])
    h=Q(at(Y,piv,cols).transpose()).solve(Q(at(Y,rest,cols).transpose()),algorithm='dixon').transpose()
    assert h*at(Y,piv,range(419))==Q(at(Y,rest,range(419)))
    def residual(t):
        return sliceq(t,rest)-h*sliceq(t,piv)
    extra=residual(v)
    base=Q([[E[i,0]] for i in range(364)])
    test=residual(base)
    assert extra.rank()==1
    # Normalize the surviving rational line and pick the first 2x2 obstruction
    # having unit denominators and nonzero determinant at 1009.
    j=next(j for j in range(2) if any(extra[i,j] for i in range(73)))
    pivot=next(i for i in range(73) if extra[i,j])
    normalized=Q([[extra[i,j]/extra[pivot,j]] for i in range(73)])
    for i in range(73):
        reading=test[i,0]-normalized[i,0]*test[pivot,0]
        if not reading or int(reading.denominator)%P==0: continue
        residue=int(reading.numerator)*pow(int(reading.denominator),-1,P)%P
        if residue: break
    else:raise ValueError('No unit separating reading')
    return dict(sign=-1 if value<0 else 1,digits=len(str(abs(value))),sha256=hashlib.sha256(str(value).encode()).hexdigest(),
                binary_mod1009=value%P,global_binary_zeros=430,plane_rank=plane.rank(),
                zero_plane_residual_rank=extra.rank(),pivot_indices=[pivot,i],parent_indices=[rest[pivot],rest[i]],
                parent_functional_mod1009=residue,normalized_line_at_i=str(normalized[i,0]))
if __name__=='__main__':
    print(json.dumps(run()))
