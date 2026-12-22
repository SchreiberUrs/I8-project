"""Exact rank certificate and independent exterior-sign checks for the longitudinal pair sum."""
import json,sys
from itertools import combinations
from math import prod
import numpy as np
import B5_ranktwo_merge as A
from B5_fourspan_sections import root,P
from geometric_trace_map import det
def oriented(r,pat):
    x,y=A.tabs([r]);a,e=pat
    return int(det(r[:,:6],P))*int(A.word(a,e,x,y)[0])%P
def pair(r,i,j):
    ids=[k for k in range(r.shape[1]) if k not in (i,j)]
    return np.column_stack(((r[:,i]+r[:,j])%P,r[:,ids]))
def diff(f,r):
    return sum((-1)**(i+j)*(int(r[0,i])*int(r[1,j])-int(r[0,j])*int(r[1,i]))*f(pair(r,i,j)) for i,j in combinations(range(r.shape[1]),2))%P
def jacobi():
    u,v,w=(2,7),(-3,4),(6,5)
    area=lambda a,b:a[0]*b[1]-a[1]*b[0]
    return sum(area(a,b)*area(tuple(x+y for x,y in zip(a,b)),c) for a,b,c in ((u,v,w),(v,w,u),(w,u,v)))
def run(build=False):
    path=root/'B5-ranktwo-merge-minor.json'
    if build:
        rec,mat,rs,cs,d=A.run();assert d==778 and len(rec)==41
        dat=dict(prime=P,source=rec,target_rows=list(map(int,rs)),source_columns=list(map(int,cs)),minor_matrix=mat[np.ix_(rs,cs)].tolist(),determinant=d)
        path.write_text(json.dumps(dat,separators=(',',':')))
    dat=json.loads(path.read_bytes());pats=[(a,e) for a,e,_ in dat['source']]
    x,y=A.tabs(A.frames(7,4,47,7542));source=np.array([A.word(*p,x,y) for p in pats])
    assert len(A.rr(source,P)[1])==41
    x,y,k=A.geom8(49,573881);v=np.array([(k*A.word(*p,x,y).reshape(k.shape)).sum(axis=1)%P for p in pats]).T
    small=v[np.ix_(dat['target_rows'],dat['source_columns'])]
    assert small.tolist()==dat['minor_matrix'] and det(small,P)==dat['determinant']==778 and not jacobi()
    r=A.frames(8,6,1,573881)[0];f=lambda z:oriented(z,pats[0])
    reference=diff(f,r);assert reference==int(v[0,0])
    for perm in ((1,0,2,3,4,5,6,7),(0,1,2,3,4,5,7,6)):
        assert (diff(f,r[:,perm])+reference)%P==0
    print('verified 41 by 41 determinant 778, both permutation checks, and area Jacobi')
if __name__=='__main__':run('--build' in sys.argv)
