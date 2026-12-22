"""Apply the intrinsic rank-five value and first derivative to the six-dimensional lower schedule."""
from rank_six_complete_allocation import *
import rank_six_complete_allocation as six
def run5(save):
    B=ROOT/'five-plane-polarizations.json';J=ROOT/'five-plane-boundary-polarizations.json';Q=ROOT/'five-plane-quaternion-components.json'
    Z={v['n']:v for v in load(B)['rows']};F={v['n']:v for v in load(J)['rows']};U={v['n']:v for v in load(Q)['arities']};G={v['n']:v for v in load(ROOT/'gram-full-rotation-65521.json')['arities']}
    old=load(ROOT/'rank-six-complete-allocation.json')
    def native(n,stage):
        free=lambda l,k:all(t or w>l or r<k for r,w,t in stage)
        b,j=U[n]['orders'];g=G.get(n,{}).get('native',[0]*5)
        return sum(h*free(l,5)+(f+t)*free(l,6) for l,h,f,t in zip((2,4,6,8,10),b['native'],j['native'],g))
    def absolute(n,stage):
        free=lambda u,v,k:all(r<k or w>u or w+t>u+v for r,w,t in stage)
        b=sum(r['label']*sum(m for u,v,m in r['absolute'] if free(u,v,5)) for r in Z[n]['rows'])
        j=sum(r['label']*min(r['absolute'],sum(m for u,v,m in r['spherical'] if free(u,v,6))) for r in F.get(n,{}).get('rows',[]))
        return b+j+G.get(n,{}).get('absolute',0)
    import inspect
    source=inspect.getsource(six.run)
    src="        st.enter_context(patch.object(meas,'load',read6));cap,low,initial,cells=measure(prepare,setup)"
    repl="""        st.enter_context(patch.object(meas,'load',read6))
        def pre():
            f,log=prepare()
            return lambda n,stage:min(f(n,stage),absolute(n,stage)),log
        def old0(mode):
            tbl,f=setup(mode)
            def select(stage,details):
                z,a,b=f(stage,details)
                return z,a,{n:min(v,native(n,stage)) for n,v in b.items()}
            return tbl,select
        cap,low,initial,cells=measure(pre,old0)"""
    assert src in source;source=source[:source.index('    out=dict(input_sha256')].replace(src,repl)+"    return cap,low,initial,cells"
    env=dict(six.__dict__);env.update(absolute=absolute,native=native);exec(source,env);cap,low,initial,cells=env['run'](False)
    assert cap<=old['capacity'] and low<=old['lower']
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),B,J,Q,ROOT/'rank_six_complete_allocation.py',ROOT/'rank-six-complete-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'five-plane-intrinsic-allocation.json').write_text(json.dumps(data,indent=2)+'\n',encoding='ascii')
    print(cap,low,data['total'],old['lower']-low,'final stage',cells[-1]['spent'],flush=True)
if __name__=='__main__':run5('--save' in sys.argv)
