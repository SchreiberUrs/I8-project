"""Six-hard one-top-soft [21] longitudinal complex in reduced degree three."""
from B5_soft_hook_sections import *
from pathlib import Path
import json
def collect(f,t,seed):
    rng=random.Random(seed);ws=[];pv={};cols=[];dim0=mult(6,(9,9,2,1))
    for trial in range(200000):
        w=(tuple(sorted(rng.choices(range(15),k=7))),rng.randrange(20),rng.randrange(15));v=f.col(t,w);z=v.copy()
        for i,y in pv.items():
            if z[i]:z=(z-int(z[i])*y)%P
        if np.any(z):
            i=int(np.flatnonzero(z)[0]);pv[i]=z*pow(int(z[i]),-1,P)%P;ws.append(w);cols.append(v)
            if len(ws)%24==0:print('source',len(ws),trial,flush=True)
            if len(ws)==dim0:break
    assert len(ws)==96
    return ws,cert(np.column_stack(cols))
def run():
    f=Hook(6);sam=frames4(6,108,934);ws,src=collect(f,f.raw(sam),39827)
    z=frames4(7,106,1108)
    def evaluate(p):
        t=f.raw(p);return np.column_stack([f.col(t,w) for w in ws])
    D=merge(z,evaluate);out=cert(D)
    print('full dimensions',[mult(n,(n+3,n+3,2,1)) for n in (5,6,7)],'source',src,'merger',out,flush=True)
    assert out[0]<=90
    rec=dict(source_dimension=96,source_det=src[1],outgoing_rank_lower=out[0],outgoing_det=out[1],field=P,words=ws)
    path=Path(__file__).with_name('B5-one-soft-hook.json')
    if path.exists():assert json.loads(path.read_bytes())==json.loads(json.dumps(rec))
    else:path.write_text(json.dumps(rec)+'\n')
if __name__=='__main__':run()

