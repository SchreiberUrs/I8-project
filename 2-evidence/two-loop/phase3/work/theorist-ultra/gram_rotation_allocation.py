"""Exact rank controls on the fourth-order absolute and projected coefficients in the lower schedule."""
import gram_symplectic_allocation as calculation
from gram_symplectic_allocation import *
def run(save):
    a=ROOT/'gram-full-rotation-65521.json';b=ROOT/'gram-full-rotation-65537.json';A=load(a)['arities'];B=load(b)['arities'];assert A==B
    data={r['n']:r for r in A};s0=ROOT/'gram-symplectic-bound.json';G=load(s0).copy()
    G['rows']=[dict(r,absolute=min(r['absolute'],data[r['n']]['absolute']),native=[min(x,y) for x,y in zip(r['native'],data[r['n']]['native'])]) for r in G['rows']]
    def read(p):return G if p==s0 else load(p)
    record=[]
    def get(*args):
        z=measure(*args);record.append(z);return z
    with patch.object(calculation,'measure',get),patch.object(calculation,'load',read):calculation.run(False)
    (cap,low,initial,cells),=record;old=load(ROOT/'gram-symplectic-allocation.json')
    assert cap<=old['capacity'] and low<=old['lower']
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),a,b,ROOT/'gram_symplectic_allocation.py',ROOT/'gram-symplectic-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'gram-rotation-allocation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print('final',cap,low,out['total'],old['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
