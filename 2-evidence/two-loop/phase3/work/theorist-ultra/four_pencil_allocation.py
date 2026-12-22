"""Compare the four-plane partial-flag label ceilings on both native and absolute calibration branches."""
import rank_three_axial_capacity as base
from rank_three_axial_capacity import *
import positive_jet_capacity as positive
import projected_jet_capacity as projected
from contextlib import ExitStack
from unittest.mock import patch
from itertools import groupby
def measure(make_abs,make_old):
    full=load(ROOT/'parity-kernel-allocation-reflected.json');f,log=make_abs();_,old=make_old('reflected')
    @cache
    def level(n,stage):
        _,b,c=old(stage,True);return min(b[n],f(n,stage)),c.get(n,0)
    stages={n:[] for n in range(4,10)}
    def cost():
        d={n:level(n,tuple(sorted(v))) for n,v in stages.items()}
        return min(int(k>=4)+sum(v[0] if n<=k else v[1] for n,v in d.items()) for k in range(3,10)),d
    rem,initial=cost();cap=rem;low=0.;cells=[]
    for rate,group in groupby(full['all_stages'],lambda x:x[0]):
        events=[]
        for p,n,r,w,t,tag in group:stages[n].append((r,w,t));events.append([n,r,w,t])
        now,vals=cost();assert now<=rem
        if now<rem:
            low+=(rem-now)*rate;cells.append(dict(tariff=rate,events=events,spent=rem-now,residual=now,by_arity=vals))
        rem=now
        if not rem:break
    assert not rem
    return cap,low,initial,cells
def run(save):
    src=ROOT/'four-plane-pencil-labels.json';old=load(ROOT/'rank-three-axial-allocation.json');raw=load(src)['rows'];H=price('horizontal').copy()
    H['sectors_with_negative_differentials']=list(H['sectors_with_negative_differentials'])+[[tag,n,j,m,mu,nu,0,prev,prev-U,U,0] for n,j,m,mu,nu,prev,L,U,*_ in raw if U<prev for tag in ('angular','nine')]
    def substitute(tag):return H if tag=='horizontal' else price(tag)
    with ExitStack() as st:
        for mod in (positive,projected):st.enter_context(patch.object(mod,'price',substitute))
        cap,low,initial,cells=measure(prepare,setup)
    assert cap<=old['capacity'] and low<=old['lower']
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'rank_three_axial_capacity.py',ROOT/'positive_jet_capacity.py',ROOT/'projected_jet_capacity.py',ROOT/'rank-three-axial-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'four-pencil-allocation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(cap,low,out['total'],old['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
