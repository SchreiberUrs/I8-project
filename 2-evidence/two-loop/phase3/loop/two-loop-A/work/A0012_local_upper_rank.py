from A0012_graph_adjoint import *
from flint import nmod_mat
p=65537
def mod(a):return nmod_mat([[int(t)%p for t in r] for r in a],p)
def cat(A,b):return nmod_mat([list(map(int,r))+list(map(int,s)) for r,s in zip(A.tolist(),b.tolist())],p)
def main():
    d,L=verify_detector_support.primary();arc=CERT/"order3-centered-separation/order3-centered-separation.zip"
    with ZipFile(arc) as z:
        cert=loadzip(z,"gram-affine-matrix-cert.json")
    G=mod(d["binary_matrix"]);P=mod([[v] for v in d['mixed_numerators']])
    K=fmpz_mat(787,364)
    for i,(idx,(ds,terms)) in enumerate(zip(cert['rem'],cert['rhs'])):
        K[idx,i]=ds
        for j,a in terms:K[cert['cols'][j],i]=-a
    GK=G*mod(K.tolist())
    print(json.dumps(dict(raw_rank=G.rank(),raw_aug=cat(G,P).rank(),local_rank=GK.rank(),local_aug=cat(GK,P).rank(),p=p)))
if __name__=='__main__':main()

