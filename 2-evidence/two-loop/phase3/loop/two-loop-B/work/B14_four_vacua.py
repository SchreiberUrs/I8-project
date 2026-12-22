"""Four physical Ward vacua for a closed ten-dimensional input, with other waves outside their eight-plane."""
from itertools import combinations
from math import prod
import numpy as np


def clifford():
    plus=[];minus=[]
    for i in range(5):
        up=np.zeros((32,32),dtype=np.int64)
        down=up.copy()
        for s in range(32):
            b=1<<i
            sign=(-1)**(s&(b-1)).bit_count()
            if s&b:down[s^b,s]=2*sign
            else:up[s|b,s]=sign
        plus.append(up);minus.append(down)
    C=plus+minus
    for i,a in enumerate(C):
        for j,b in enumerate(C):
            assert np.array_equal(a@b+b@a,2*int((i-j)%10==5)*np.eye(32,dtype=np.int64))
    return C


def determinant(A):
    X=[[int(x) for x in row] for row in A];d=1;sign=1
    for i in range(len(X)-1):
        k=next(j for j in range(i,len(X)) if X[j][i])
        if k!=i:X[i],X[k]=X[k],X[i];sign=-sign
        p=X[i][i]
        for j in range(i+1,len(X)):
            for k in range(i+1,len(X)):
                v=p*X[j][k]-X[j][i]*X[i][k];assert v%d==0
                X[j][k]=v//d
        d=p
    return sign*X[-1][-1]


def certificate():
    C=clifford()
    E=np.eye(10,dtype=np.int64)
    pair=lambda a,b:int(a[:5]@b[5:]+a[5:]@b[:5])
    slash=lambda v:sum((int(x)*a for x,a in zip(v,C)),np.zeros((32,32),dtype=np.int64))
    u,v=E[0],E[5]
    p=[E[1],E[6],E[2],E[7],E[0]+E[5]-2*E[1]+E[3]-E[8]]
    p.append(-sum(p))
    assert all(not pair(k,k) for k in p) and not any(sum(p))
    assert pair(p[0],p[1])==pair(p[2],p[3])==pair(u,v)==1
    assert all(not pair(k,n) for k in p[:4] for n in (u,v))
    assert all(pair(k,n) for k in p[4:] for n in (u,v))
    blocks=[slash(n)@slash(k) for n,k in zip((u,u,v,v),p)]
    selections=[np.nonzero(np.any(z,axis=1))[0] for z in blocks]
    assert [len(q) for q in selections]==[8]*4
    W=np.vstack([z[ix] for z,ix in zip(blocks,selections)])
    d=determinant(W)
    assert d and all(np.count_nonzero(row)==1 for row in W)
    return {'creation_map_row_ranks':[8]*4,'stacked_integer_minor':d,
            'chosen_rows':[[int(k) for k in ix] for ix in selections],
            'last_two_limiting_normal_components':[[pair(k,u),pair(k,v)] for k in p[4:]],
            'span_of_first_four_physical_slots':256**4,
            'applicability':'closed physical amplitudes of the marked input and binary factors; arbitrary primary Ward currents require their own consistency and calibration'}


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))

