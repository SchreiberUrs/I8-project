"""Rebuild the unique second-middle correction and verify it on all eight charges."""
from B7_3222_correct import Kernel,ROOT,F,np,json,sha256,Path,product
from B7_3222_second import project_high,delta,lift_middle,rows,project
from B6_split_to_unit import embedding
from collections import defaultdict
from functools import cache
from flint import fmpq_mat

@cache
def low(d,j):
    return [(c,w,a[j]) for (c,w),a in rows('extra',d).items() if a[j]]

def expand():
    source=ROOT/'B7-3222-second-lift.json';doc=json.loads(source.read_bytes())
    m=Kernel();n,states=m.start();coeff=[F(v) for v in doc['correction']]
    assert len(coeff)==n
    out=defaultdict(F)
    for d,x in states.items():
        # Sparse rows: summing just the nonzero basis coordinates avoids
        # introducing object arithmetic on the tall, mostly empty matrix.
        ids,_=m.indices(d,(0,0,0));sg=(-1)**(d[0]*d[1]+(d[0]+d[1])*d[3])
        for ik in np.flatnonzero(np.any(x!=0,axis=1)):
            h=sum(int(x[ik,j])*coeff[j] for j in np.flatnonzero(x[ik]));j,k,b,l=map(int,ids[ik])
            if not h:continue
            for (ud,y),(uc,z),(a,ua,q) in product(embedding('large',d[0],False)[j],embedding('mid',d[1],False)[k],low(d[3],l)):
                out[a,b,ua+(uc<<16)+(ud<<24)]+=h*sg*y*z*q
    return {k:v for k,v in out.items() if v}
def run():
    p=ROOT/'B7-3222-second-obstruction.json';doc=json.loads(p.read_bytes())
    v={(a,-1,w):F(c) for a,w,c in doc['double_shifted_terms']};lift=lift_middle(v)
    e=expand();test=project_high(delta(e,0))
    target={(a,b,w):F(c) for i,a,b,w,c in doc['obstruction'] if i==0}
    key=next(iter(test));scale=target[key]/test[key];assert scale
    for k,c in e.items():lift[k]=lift.get(k,0)-scale*c
    out={k:v for k,v in lift.items() if v}
    for i in range(8):
        z=project_high(delta(out,i));assert not z,(i,len(z),next(iter(z.items())))
    data=dict(double_shifted=[[a,b,w,str(v)] for (a,b,w),v in sorted(out.items())],
        correction_scale=str(scale),correction_terms=len(e),eight_closure_checks=8,
        inputs={x.name:sha256(x.read_bytes()).hexdigest() for x in (p,Path(__file__),ROOT/'B7-3222-second-lift.json')})
    dst=ROOT/'B7-3222-two-hardened.json';dst.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('two middle hardenings',len(out),len(e),scale,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
