"""GL3 characters in the actual derivative multidegrees of the reduced endpoint."""
from clebsch_jet_probe import upper_graphs,plan_function,np,source_graphs
from itertools import permutations,product
from functools import cache
from collections import Counter
@cache
def sym(d,k):
    W=np.zeros((k+1,10,10,10),dtype=np.int64);W[0,0,0,0]=1
    for a in range(d+1):
        for b in range(d-a+1):
            c=d-a-b
            for i in range(1,k+1):W[i,a:,b:,c:]+=W[i-1,:10-a,:10-b,:10-c]
    return [(tuple(map(int,t)),int(W[(k,)+tuple(t)])) for t in np.argwhere(W[k])]
def mult(P,g):
    W=np.zeros((10,10,10),np.int64);W[0,0,0]=1
    for d,k in sorted(Counter(P).items()):
        z=np.zeros_like(W)
        for (a,b,c),v in sym(d,k):z[a:,b:,c:]+=v*W[:10-a,:10-b,:10-c]
        W=z
    L=(7,7,7-g);D=(2,1,0);m=0
    for t in permutations(D):
        w=tuple(a+b-c for a,b,c in zip(L,D,t))
        if min(w)>=0:m+=(-1)**sum(x<y for j,x in enumerate(t) for y in t[j+1:])*int(W[w])
    return m
def profiles():
    S=set()
    for graph in upper_graphs().reshape(-1,12):
        deg,r,*_=plan_function()(tuple(graph))
        for y in range(1,r):S.add((tuple(sorted([d+1 for d in deg]+[1,1+r-y])),y+1))
    return sorted(S)
if __name__=='__main__':
    p=profiles();M=[mult(*row) for row in p]
    print(len(p),'profiles; invariant dimensions',sum(M),'maximum',max(M),'histogram',Counter(M))

