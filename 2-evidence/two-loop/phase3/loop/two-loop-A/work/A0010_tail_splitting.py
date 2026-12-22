"""Compatible normalization of two independently specified quintic starts
by lower sextic additions. Nonzero modular minor proves invertibility of
the indicated Q map. Its reduced right inverse is printed as a check."""
from A0010_verify_matrix import W,read,P,piv,controls
from A0010_joint3111 import solve
from fractions import Fraction as Q
import json
def main():
    controls()
    a=read(W/'A0010-matrix-final.json');r=read(W/'A0010-residual.json')
    t=read(W/'A0010-Q3330.json')
    top=[Q(v) for v in t['homogeneous']];assert all(v.denominator==1 for v in top)
    labels=['3330 normalized','3210 flag 0','3210 flag 1','3210 flag 2'];cols=[1,2,3,4]
    A=[[int(row[i])%P for i in cols] for row in [top,*a['homogeneous_columns'][:3]]]
    ps,det=piv(A);assert len(ps)==4 and det==(-1512*21001)%P
    right=[solve(A,[int(i==j) for i in range(4)]) for j in range(4)]
    scalar_pivots=[]
    for k,row in zip('abcd',r['coefficient_rows']):
        i=next(i for i,v in enumerate(row[:-1]) if v);scalar_pivots.append([k,i,row[i]])
    return dict(rational_quintic_seeds=['Cayley times Gram determinant times sum of squared masses','paired extremal E and conjugate with middle M/3'],
                independent_quintic_starts=2,output_coordinates=labels,lower_columns=cols,
                determinant_mod_65537=det,matrix_mod_65537=A,columns_of_inverse_mod_65537=right,
                four_individual_3210_coefficient_witnesses_mod_65537=scalar_pivots,
                normalization='Given any compatible lift u, subtract h_[1,2,3,4] times M_Q^{-1} R(u). Both seeds then read zero on the four stated coordinates.',
                fifth_read='No simultaneous additional normalization follows from this minor.')
if __name__=='__main__':print(json.dumps(main(),indent=2))

