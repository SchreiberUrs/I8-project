"""Replay the undifferentiated four-span row ranks on explicit weight-20 angular-two sections."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse,contextlib,json
from B11_hook_reference import setup,W,ARCH,PROJ
def digest(p):return sha256(p.read_bytes()).hexdigest()
def grading(cand):
    nodes,ne,mass=cand
    # Each augmented/full determinant contains four physical rows; a symplectic bracket has two.
    return 4*sum(bool(v[0]) for v in nodes)+2*sum(not v[0] for v in nodes)+4*len(mass)
def main():
    a=argparse.ArgumentParser();a.add_argument('block',choices=('prior','later'));o=a.parse_args()
    setup()
    import B5_fourspan_mixed as M, B5_fourspan_cluster_five as C
    deps=[Path(__file__),W/'B11_hook_reference.py',W/'B5_fourspan_lowering.py',W/'B5_fourspan_mixed.py',
          W/'B5_fourspan_sections.py',W/'B5_fourspan_extreme.py',ARCH/'seven-gram-leading-exact.json',
          ARCH/'seven-gram-even-fourier.json']
    saved={};deg=Counter()
    log=W/f'B11-value-rank-{o.block}.log'
    if o.block=='prior':
        rows=[('110',4),('220',12),('310',12),('400',12)]
        with log.open('w',encoding='utf-8') as out,contextlib.redirect_stdout(out):
            for name,n in rows:
                s=W/f'B5-4D-mixed-{name}-{n}.json';deps.append(s)
                d=json.loads(s.read_bytes())
                for c in d['columns']:deg[grading(c['tensor'])]+=1
                k=M.run(tuple(map(int,name)),n,0,'verify');saved[name]=k
                print('finished',name,k,flush=True)
        assert saved==dict(zip(('110','220','310','400'),(72,482,112,70)))
    else:
        s=W/'B5-4D-cluster-five-15.json';deps.extend([s,W/'B5_fourspan_cluster_five.py',W/'B5_fourspan_cluster.py',W/'B5_fourspan_joint.py'])
        d=json.loads(s.read_bytes());by=[0]*5
        for c in d['columns']:
            deg[grading(c['tensor'])]+=1;by[c['label']]+=len(c['pivots'])
        with log.open('w',encoding='utf-8') as out,contextlib.redirect_stdout(out):k=C.main(15,0,1)
        assert k==672 and by==[445,103,99,17,8]
        saved=dict(zip(('321','330','411','422','440'),by))
    assert set(deg)=={24}
    dst=W/f'B11-value-rank-{o.block}.json'
    dst.write_text(json.dumps(dict(mode='values only; no derivative rows',prime=1009,ranks=saved,total=sum(saved.values()),
         physical_spinor_degrees=dict(deg),inputs={p.name:digest(p) for p in deps}),indent=2)+'\n',encoding='utf-8')
    print(o.block,saved,dict(deg),digest(dst),flush=True)
if __name__=='__main__':main()

