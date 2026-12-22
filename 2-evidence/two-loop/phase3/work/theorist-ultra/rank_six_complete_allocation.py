"""Price a lower schedule using only ordinary external momentum ranks three through six."""
from four_pencil_allocation import *
import four_pencil_allocation as meas
def run(save):
    receipts=[ROOT/f'cubic-label-apolarity-{p}-{s}.json' for p,s in ((65521,6479),(65537,13357))]
    assert all(all(size==rank for b,size,rank in load(r)['ranks']) for r in receipts)
    old=load(ROOT/'cubic-complete-allocation.json');g0=ROOT/'gram-full-rotation-65521.json';gram={r['n']:r for r in load(g0)['arities']};baseGram={r['n']:r for r in load(ROOT/'gram-symplectic-bound.json')['rows']}
    H=price('horizontal').copy();raw=load(ROOT/'four-plane-pencil-labels.json')['rows']
    H['sectors_with_negative_differentials']=list(H['sectors_with_negative_differentials'])+[[tag,n,j,m,mu,nu,0,pr,pr-U,U,0] for n,j,m,mu,nu,pr,L,U,*_ in raw if U<pr for tag in ('nine','angular')]
    def substitute(tag):return H if tag=='horizontal' else price(tag)
    def factory(mod,ang):
        original=mod.make;reader=mod.load
        def get(mode):
            def assemble(allowgram):
                def read(p):
                    x=reader(p)
                    if p.name==('A0020-angular-gale-rank.json' if ang else 'A0020-gale-rank.json'):
                        x=dict(x,rows=[r for r in x['rows'] if not (r[0] in (8,9) and r[1]==3 or r[0] in gram and r[1]==4 and not allowgram)])
                    return x
                with patch.object(mod,'load',read):return original(mode)
            kernel=assemble(False);g=assemble(True)
            @cache
            def budget(n,stage):
                v=kernel(n,stage)
                if n not in gram:return v
                if ang:cap=sum(a for l,a in zip((2,4,6,8,10),gram[n]['native']) if not any(not t and w<=l and r>=6 for r,w,t in stage))
                else:
                    w=min([30]+[w for r,w,t in stage if r>=6 and not t]);z=Counter(v%2 for u,v in baseGram[n]['all_types'] if u<w)
                    cap=min(gram[n]['absolute'],max(z.values(),default=0))
                return v+min(g(n,stage)-v,cap)
            return budget
        return get
    def read6(p):
        x=load(p)
        if p.name=='parity-kernel-allocation-reflected.json':x=dict(x,all_stages=[r for r in x['all_stages'] if r[2]<=6])
        return x
    with ExitStack() as st:
        for mod in (positive,projected):st.enter_context(patch.object(mod,'price',substitute))
        a=factory(positive,False);b=factory(projected,True)
        for mod,fn in ((base,a),(positive,a),(projected,b)):st.enter_context(patch.object(mod,'make',fn))
        st.enter_context(patch.object(meas,'load',read6));cap,low,initial,cells=measure(prepare,setup)
    assert cap<=old['capacity'] and low<=old['lower'] and max(e[1] for c in cells for e in c['events'])==6
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),g0,ROOT/'four-plane-pencil-labels.json',ROOT/'four_pencil_allocation.py',ROOT/'cubic-complete-allocation.json',*receipts)},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'rank-six-complete-allocation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(cap,low,out['total'],old['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
