"""Reprice with the leading Gram symbol inside the simultaneously invariant two-quaternionic-factor oscillator."""
from four_pencil_allocation import *
from contextlib import ExitStack
def run(save):
    src=ROOT/'gram-symplectic-bound.json';gram={v['n']:v for v in load(src)['rows']};old=load(ROOT/'four-pencil-allocation.json')
    raw=load(ROOT/'four-plane-pencil-labels.json')['rows'];H=price('horizontal').copy()
    H['sectors_with_negative_differentials']=list(H['sectors_with_negative_differentials'])+[[tag,n,j,m,mu,nu,0,prev,prev-U,U,0] for n,j,m,mu,nu,prev,L,U,*_ in raw if U<prev for tag in ('angular','nine')]
    def substitute(tag):return H if tag=='horizontal' else price(tag)
    def factory(mod,ang):
        original=mod.make;reader=mod.load
        def get(mode):
            full=original(mode)
            def read(p):
                x=reader(p)
                if p.name==('A0020-angular-gale-rank.json' if ang else 'A0020-gale-rank.json'):
                    x=dict(x);x['rows']=[r for r in x['rows'] if r[1]!=4 or r[0] not in gram]
                return x
            with patch.object(mod,'load',read):small=original(mode)
            @cache
            def budget(n,stage):
                prev=full(n,stage)
                if n not in gram:return prev
                a=gram[n]
                if ang:
                    left=sum(v for ell,v in zip((2,4,6,8,10),a['native']) if not any(not t and w<=ell and r>=6 for r,w,t in stage))
                else:
                    w=min([30]+[w for r,w,t in stage if r>=6 and not t])
                    count=Counter(v%2 for u,v in a['all_types'] if u<w)
                    left=min(a['absolute'],max(count.values(),default=0))
                return min(prev,small(n,stage)+left)
            return budget
        return get
    with ExitStack() as st:
        for mod in (positive,projected):st.enter_context(patch.object(mod,'price',substitute))
        pos=factory(positive,False);prj=factory(projected,True)
        st.enter_context(patch.object(base,'make',pos));st.enter_context(patch.object(positive,'make',pos));st.enter_context(patch.object(projected,'make',prj))
        cap,low,initial,cells=measure(prepare,setup)
    assert cap<=old['capacity'] and low<=old['lower']
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'four_pencil_allocation.py',ROOT/'four-pencil-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'gram-symplectic-allocation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(cap,low,out['total'],old['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
