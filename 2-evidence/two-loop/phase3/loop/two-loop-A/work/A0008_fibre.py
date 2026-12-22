"""Evaluate each of the 41 integral section polynomials in the actual A6 fibre.
The two spectator slots evaluate an alternating form on the four quotient labels.
Full integer entries are formed by explicit permutation sums and six independent
rows are certified without any assumption about the eight-field connecting map.
"""
from A0008_merge import *
from A0006_seven_markings import PTS
from hashlib import sha256
def main():
    controls();d=Path(__file__).parent/'A0008_inputs'
    pats=[(a,e) for a,e,z in json.loads((d/'B5-ranktwo-merge-minor.json').read_bytes())['source']]
    P=list(map(list,zip(*PTS)));U=[[int(i==j+2)-int(i==6) for i in range(7)] for j in range(4)]
    D=det([r[:6] for r in P+U]);assert D
    flags=[P+[U[i],U[j]] for i,j in combinations(range(4),2)]
    X=[area(P,i,j) for i,j in pairs]
    xm,xs=action(pairs);ym,ys=action(quads)
    X=np.array(X,dtype=object)
    Y=np.array([minors(f)[1] for f in flags],dtype=object)
    xx=[X[ix]*sg for ix,sg in zip(xm,xs)];yy=[Y[:,ix]*sg for ix,sg in zip(ym,ys)]
    cols=[]
    for a,e in pats:
        controls();prod=yy[a].copy()
        for j in e:prod*=xx[j]
        cols.append([int(v) for v in prod.sum(axis=1)])
    M=fmpz_mat(cols).transpose();assert M.rank()==6
    piv=[]
    for i in range(41):
        v=piv+[i]
        sub=fmpz_mat([[M[j,k] for k in v] for j in range(6)])
        if sub.rank()>len(piv):piv=v
        if len(piv)==6:break
    assert sub.ncols()==6 and sub.det()
    print(json.dumps(dict(label_basis=U,longitudinal=P,frame_det=D,rank=6,columns=piv,minor=str(sub.det()),
        matrix=[[str(M[i,j]) for j in range(41)] for i in range(6)]),indent=2))
if __name__=='__main__':main()
