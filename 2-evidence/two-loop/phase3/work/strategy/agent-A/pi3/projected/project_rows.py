"""Project raw boundary columns using the forty-two published integral covectors."""
from fractions import Fraction
import gzip, json, sys, zipfile
import numpy as np
import absolute_boundary as ab
P=ab.P
def mod(x):
    v=Fraction(x)
    return v.numerator*pow(v.denominator,-1,P)%P
def kernel(M):
    A=np.asarray(M,dtype=np.int64).copy()%P
    piv=[];i=0
    for j in range(A.shape[1]):
        rows=np.flatnonzero(A[i:,j])
        if not len(rows):continue
        t=i+int(rows[0]);A[[i,t]]=A[[t,i]]
        A[i]=A[i]*pow(int(A[i,j]),-1,P)%P
        cc=A[:,j].copy();cc[i]=0;A=(A-cc[:,None]*A[i])%P
        piv.append(j);i+=1
        if i==len(A):break
    free=[k for k in range(A.shape[1]) if k not in piv]
    K=np.zeros((len(free),A.shape[1]),dtype=np.int64)
    for j,f in enumerate(free):
        K[j,f]=1;K[j,piv]=-A[:i,f]%P
    assert not (np.asarray(M)@K.T%P).any()
    return piv,K
def main():
    with zipfile.ZipFile(ab.D9) as z:fixed=json.loads(gzip.decompress(z.read("d9-fixed-inputs.json.gz")))
    centre=ab.D9.parents[2]/"order3-centered-separation/order3-centered-separation.zip"
    with zipfile.ZipFile(centre) as z:aff=json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    assert [z["row"] for z in aff]==fixed["primitive_labels"]
    L=np.array([[int(x)%P for x in t["coeff"]] for t in aff],dtype=np.int64)
    R=np.array([[int(x)%P for x in row] for row in fixed["relative_columns_numerator"]])
    assert L.shape==(42,262) and not (L@R%P).any()
    lifts=np.array([[mod(x) for x in row] for row in fixed["primitive_upper_columns"]],dtype=np.int64)
    _,K=kernel(lifts.T);rows=(K@L)%P
    assert rows.shape==(32,262) and len(kernel(rows)[0])==32
    doc=json.loads((ab.HERE/("absolute-"+str(P)+".json")).read_text())
    cols=np.array(doc["columns"],dtype=np.int64).T
    image=rows@cols%P
    basis,relations=kernel(image)
    source=np.array([mod(Fraction(int(x),int(fixed["mixed_denominator"]))) for x in fixed["mixed_numerators"]])
    target=rows@source%P
    augmented,_=kernel(np.column_stack([image,target]))
    out=dict(prime=P,tested_words=doc["words"],nonzero_columns=len(doc["columns"]),projected_rank=len(basis),
             projected_rank_with_source=len(augmented),basis_words=[doc["entries"][j] for j in basis],
             basis_columns_on_rows=image[:,basis].tolist(),source_on_rows=target.tolist())
    (ab.HERE/("projection-"+str(P)+".json")).write_text(json.dumps(out,separators=(",",":"))+"\n",encoding="ascii")
    print(P,doc["words"],len(basis),len(augmented),[doc["entries"][j]["number"] for j in basis])
if __name__=="__main__":main()
