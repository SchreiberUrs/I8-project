"""Apply the two extremal three-plane tests to the cubic four-plane coefficients."""
from four_pencil_allocation import *
def run(save):
    s0=ROOT/'cubic-extreme-labels.json';C=load(s0);bad=set(tuple(x[0]) for x in C['absolute_caps']);special=tuple(C['native_caps'][1][0]);native=C['native_caps'][1][1]
    g0=ROOT/'gram-full-rotation-65521.json';gram={r['n']:r for r in load(g0)['arities']};baseGram={r['n']:r for r in load(ROOT/'gram-symplectic-bound.json')['rows']}
    old=load(ROOT/'gram-rotation-allocation.json');H=price('horizontal').copy();raw=load(ROOT/'four-plane-pencil-labels.json')['rows']
    H['sectors_with_negative_differentials']=list(H['sectors_with_negative_differentials'])+[[tag,n,j,m,mu,nu,0,pr,pr-U,U,0] for n,j,m,mu,nu,pr,L,U,*_ in raw if U<pr for tag in ('nine','angular')]
    def substitute(tag):return H if tag=='horizontal' else price(tag)
    def factory(mod,ang):
        original=mod.make;reader=mod.load
        def get(mode):
            def assemble(allowgram,allowcub):
                def read(p):
                    x=reader(p)
                    if p.name==('A0020-angular-gale-rank.json' if ang else 'A0020-gale-rank.json'):
                        rr=[]
                        for r in x['rows']:
                            n,j,m,mu=r[:4];mu=tuple(mu)
                            if n in gram and j==4 and not allowgram:continue
                            if n==9 and j==3 and mu in bad and not (allowcub and mu==special):continue
                            rr.append(r)
                        x=dict(x,rows=rr)
                    return x
                with patch.object(mod,'load',read):return original(mode)
            kernel=assemble(False,False);g=assemble(True,False);cub=assemble(False,True) if ang else None
            @cache
            def budget(n,stage):
                v=kernel(n,stage);v0=v
                if n in gram:
                    if ang:cap=sum(a for l,a in zip((2,4,6,8,10),gram[n]['native']) if not any(not t and w<=l and r>=6 for r,w,t in stage))
                    else:
                        w=min([30]+[w for r,w,t in stage if r>=6 and not t]);z=Counter(v%2 for u,v in baseGram[n]['all_types'] if u<w)
                        cap=min(gram[n]['absolute'],max(z.values(),default=0))
                    v+=min(g(n,stage)-v0,cap)
                if ang and n==9:
                    cap=sum(a for l,a in zip((2,4,6,8,10),native) if not any(not t and w<=l and r>=7 for r,w,t in stage))
                    v+=min(cub(n,stage)-v0,cap)
                return v
            return budget
        return get
    with ExitStack() as st:
        for mod in (positive,projected):st.enter_context(patch.object(mod,'price',substitute))
        a=factory(positive,False);b=factory(projected,True)
        st.enter_context(patch.object(base,'make',a));st.enter_context(patch.object(positive,'make',a));st.enter_context(patch.object(projected,'make',b))
        cap,low,initial,cells=measure(prepare,setup)
    assert cap<=old['capacity'] and low<=old['lower']
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),s0,g0,ROOT/'four-plane-pencil-labels.json',ROOT/'four_pencil_allocation.py',ROOT/'gram-rotation-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'cubic-extreme-allocation.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(cap,low,out['total'],old['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv)
