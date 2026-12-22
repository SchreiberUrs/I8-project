"""Test the specified section on every column of two actual rational boundary maps."""
from pathlib import Path
from fractions import Fraction as Q
import json
from flint import fmpq_mat
here=Path(__file__).resolve().parent
def mat(rows):
    return fmpq_mat([[str(x) for x in r] for r in rows])
def piv(A):
    R,rank=A.rref()
    return [next(j for j in range(A.ncols()) if R[i,j]) for i in range(rank)]
def sub(A,I,J):
    return fmpq_mat([[A[i,j] for j in J] for i in I])
def section(A):
    J=piv(A);I=piv(sub(A,range(A.nrows()),J).transpose())
    ai=sub(A,I,J).inv();S=fmpq_mat(A.ncols(),A.nrows())
    for k,j in enumerate(J):
        for l,i in enumerate(I):S[j,i]=ai[k,l]
    assert A*S*A==A and S*A*S==S
    return I,J,S
def main():
    src=here/'independent-N6-maps.json'
    data=json.loads(src.read_bytes())
    a,b=[mat(data[k]) for k in ['D1','D2']]
    assert not any((a*b).entries())
    res={}
    for name,A in [('D1',a),('D2',b)]:
        I,J,S=section(A)
        res[name]=dict(shape=[A.nrows(),A.ncols()],rank=len(J),rows=I,columns=J,
            image_identity=True,section_identity=True)
    print(json.dumps(res))
if __name__=='__main__':main()
