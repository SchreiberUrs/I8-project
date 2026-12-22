"""Check the physical spinor degrees on a published conserving integral flag by exact dilation."""
from itertools import product
from pathlib import Path
import json
import numpy as np
from B11_contacts import W,CHI,O,PERM,positions,es,emap,closed_masks,digest
from B11_hook_exact import integral_exterior
ROOT=CHI/'work/symmetric-contact-block'
def tensor(l,row):
    m=integral_exterior([*l,row])
    ans=np.zeros((5040,4,4),dtype=object)
    for s,t,u in product((0,1),repeat=3):
        i,j,c,x,y=positions(s,t,u,4,5)
        ans+=(c*m[i]*m[j])[:,None,None]*l[:,x].T[:,:,None]*l[:,y].T[:,None,:]
    return ans
def eval_source(L,z,w,recipes):
    X=tensor(L,z);Y=tensor(L,w)
    def dual(v):
        r=np.empty_like(v)
        for i in range(4):
            for j in range(4):
                r[:,i,j]=v[:,i^1,j^1]*int(O[i,i^1]*O[j,j^1])
        return r
    DX,DY=dual(X),dual(Y)
    m=integral_exterior(L)[closed_masks(es)][emap]
    buf={};out=[]
    for e,f,perm,edges in recipes:
        assert (e,f)==(4,5) and len(edges)==2
        k=tuple(perm)
        if k not in buf:
            q=PERM(perm)
            buf[k]=(X*DY[q]+Y*DX[q]).sum(axis=(1,2))
        v=buf[k]*m[:,edges[0]]*m[:,edges[1]]
        out.append(int(v.sum()))
    return out
def main():
    file=ROOT/'frame-18001.json';d=json.loads(file.read_bytes());src=CHI/'SYMMETRIC-CONTACT-BLOCK.json'
    rel=json.loads(src.read_bytes())['patterns']
    L=np.array(d['L'],dtype=object);z,w=[np.array(d[k][-1],dtype=object) for k in ('Z','W')]
    vals=eval_source(L,z,w,rel);double=eval_source(2*L,z,w,rel)
    assert vals==list(map(int,d['row'])) and all(y==2**28*x for x,y in zip(vals,double))
    count=sum(bool(x) for x in vals);assert count
    deps=[Path(__file__),file,src,CHI/'REBUILD-SYMMETRIC-CONTACTS.py',CHI/'work/source/seven_gram_internal_bridges.py',CHI/'work/source/seven_gram_full_symmetric.py',W/'B11_hook_exact.py']
    out=W/'B11-homogeneity.json'
    out.write_text(json.dumps(dict(dilation=2,frame=18001,nonzero_columns=count,columns=len(rel),all_rows_match_published=True,
       ordinary_spinor_degree=28,required_spinor_degree=24,delta_spinor_degree=16,total_momentum_weight=22,
       normalized_physical_momentum_weight=20,example=dict(index=0,undilated=str(vals[0]),doubled=str(double[0]),ratio=str(2**28),weight20_ratio=str(2**24)),
       all_values_at_scale_two=[str(y) for y in double],inputs={s.name:digest(s) for s in deps}),indent=2)+'\n',encoding='utf-8')
    print(count,vals[0],double[0],digest(out),flush=True)
if __name__=='__main__':main()

