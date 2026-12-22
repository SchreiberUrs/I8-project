"""Certify the 3111 Bose specialization, its overlap with 3321, and the tested lower image."""
from B5_soft_tate_weights import nmod_mat
from itertools import combinations
from hashlib import sha256
from pathlib import Path
import numpy as np,json,sys
W=Path(__file__).parent;P=65537
def mat(m):return nmod_mat([[int(v)%P for v in row] for row in m],P)
def minor(rows):
    m=mat(rows);rank=m.rank()
    if not rank:return None
    for ii in combinations(range(len(rows)),rank):
        for jj in combinations(range(len(rows[0])),rank):
            d=int(mat([[rows[i][j] for j in jj] for i in ii]).det())
            if d:return dict(rows=ii,columns=jj,residue=d,rank=rank)
def main(fi):
    src=W/f'B6-3111-all-flag{fi}.json';ref=W/'B6-3321-global-minor.json'
    a=json.loads(src.read_bytes());assert set(a['summary'])==set('3456') and len(a['values'])==48
    v=np.array(list(a['summary'].values()),dtype=np.int64).sum(axis=(0,2))%P
    rs=a['flag'];h=((1,0),(0,1),(-1,-1))
    vv=[[x*b-y*c for c,b in h] for x,y in [rs[j] for j in (0,2,3)]]
    dot=lambda x,y:sum(i*j for i,j in zip(x,y))
    d=[dot(vv[i],vv[i])*dot(vv[(i+1)%3],vv[(i+2)%3])**2 for i in range(3)]
    lng=[3*y-sum(d) for y in d];assert any(lng)
    assert mat(v).rank()<=1,('two labelled reads of one Bose scalar disagree',v)
    nz=[i for i in (0,1) if np.any(v[i])]
    b=json.loads(ref.read_bytes());c=np.array(b['normalized'],dtype=np.int64)
    arr=[q.tolist() for q in c]+([v[nz[0],1:].tolist()] if nz else [[0]*8])
    picked=minor(arr);rat=None
    if len(nz)==2:
        col=next(j for j in range(9) if v[0,j]);rat=int(v[1,col])*pow(int(v[0,col]),-1,P)%P
        assert np.array_equal(v[1],v[0]*rat%P)
    out=dict(prime=P,flag=rs,standard=lng,columns=['GX']+[f'h{i}' for i in range(8)],labelled=v.tolist(),ratio=rat,chosen=nz[0] if nz else 0,combined_lower=arr,minor=picked,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (src,ref)})
    (W/f'B6-3111-result-flag{fi}.json').write_text(json.dumps(out,indent=1)+'\n');print(out)
if __name__=='__main__':main(int(sys.argv[1]) if sys.argv[1:] else 0)

