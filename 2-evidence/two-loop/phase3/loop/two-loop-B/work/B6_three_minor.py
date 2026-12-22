"""Minimal 3321 read matrix and the independent A10 3210 transported direction."""
from pathlib import Path
from hashlib import sha256
import json
from itertools import combinations
import numpy as np
W=Path(__file__).parent;A=W.parents[1]/'two-loop-A';P=65537
def main():
    paths=[W/'B6-3321-full-flag0.json',W/'B6-3321-thin-flag0.json',W/'B6-homogeneous-sector-audit.json',A/'outbox/NOTE-A-0010-8.md',A/'outbox/NOTE-A-0010-11.md',A/'work/A0010-3210-extended-flag0.json']
    full,thin,control=[json.loads(p.read_bytes()) for p in paths[:3]]
    assert full['flag']==thin['flag'] and len(control['checks'])==8
    def matrix(q):
        assert len(q['values'])==120 and set(q['summary'])==set('3456')
        return np.array(list(q['summary'].values()),dtype=np.int64).sum(axis=(0,2))%P
    M=matrix(full);T=matrix(thin)
    q=np.array([0,0,0,2,2,6,7,0],dtype=np.int64);q2=np.array([0,0,0,2,-2,0,-1,2])
    assert np.array_equal(M[:,:2],T[:,:2]) and np.array_equal(M@q%P,T[:,2]) and np.array_equal(M@q2%P,T[:,3])
    assert not np.any(M@q%P)
    a=json.loads(paths[-1].read_bytes())
    partial=sum(np.array(z,dtype=np.int64).sum(axis=0) for z in a['summary'].values())%P
    assert partial.tolist()==[0,0,12712,0] and set(a['summary'])==set('3456')
    dets=[]
    for i,j in combinations(range(8),2):
        d=int(M[0,i]*M[1,j]-M[0,j]*M[1,i])%P
        if d:dets.append([i,j,d,d*int(partial[2])%P])
    p0=((1,0),(0,1),(-1,-1));rs=full['flag'];cross=lambda u,v:u[0]*v[1]-u[1]*v[0]
    C=sum(cross(h,rs[0])**2*cross(h,rs[3]) for h in p0);assert C==7
    out=dict(inputs={str(p):sha256(p.read_bytes()).hexdigest() for p in paths},prime=P,flag=rs,C=C,full=M.tolist(),normalized=(M*pow(C,-1,P)%P).tolist(),thin=T.tolist(),A_3210_restricted=partial.tolist(),nonzero_minors=dets)
    dest=W/'B6-3321-global-minor.json';dest.write_text(json.dumps(out,indent=2)+'\n')
    print({k:v for k,v in out.items() if k!='inputs'})
if __name__=='__main__':main()
