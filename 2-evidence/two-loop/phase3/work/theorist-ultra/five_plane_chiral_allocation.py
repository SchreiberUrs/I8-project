"""Jointly bound the rank-four restriction, its five-plane ideal and the new rank-five derivative kernel."""
from five_plane_intrinsic_allocation import *
from functools import cache
def run_ideal(save):
    B=ROOT/'five-plane-polarizations.json';J=ROOT/'five-plane-boundary-polarizations.json';Q=ROOT/'five-plane-quaternion-components.json';D=ROOT/'five-plane-rank-four-ideal.json'
    Z={v['n']:v for v in load(B)['rows']};F={v['n']:v for v in load(J)['rows']};U={v['n']:v for v in load(Q)['arities']};G={v['n']:v for v in load(ROOT/'gram-full-rotation-65521.json')['arities']}
    caps=ROOT/'five-plane-chiral-ideal-caps.json';rs=load(caps)['results'];jetcap,pure=[{(r['n'],tuple(c['beta'])):c['cap'] for r in v['arities'] for c in r['cells']} for v in rs]
    signed=ROOT/'five-plane-absolute-components.json';S={(v['n'],tuple(w['beta'])):w for v in load(signed)['arities'] for w in v['rows']}
    old=load(ROOT/'five-plane-signed-allocation.json')
    def bounds(n,stage,native,body4):
        free=lambda u,v,k:all(r<k or w>u or (t!=0 if native else w+t>u+v) for r,w,t in stage)
        full=ker=0
        if native:
            b,j=U[n]['orders'];g=G.get(n,{}).get('native',[0]*5)
            for row in b['rows']:
                L=row['label'];d=min(L,pure.get((n,tuple(row['beta'])),0))
                for l,v in zip((2,4,6,8,10),row['native']):
                    if free(l,0,5):ker+=v*d;full+=v*(L if free(l,0,4) else d)
            jet=sum((h+t)*free(l,0,6) for l,h,t in zip((2,4,6,8,10),[sum(row['native'][i]*jetcap.get((n,tuple(row['beta'])),0) for row in j['rows']) for i in range(5)],g))
        else:
            for row in Z[n]['rows']:
                L=row['label'];d=min(L,pure.get((n,tuple(row['beta'])),0))
                for u,v,connected,trace,m in S[n,tuple(row['beta'])]['absolute']:
                    if free(u,v,5):ker+=m*d;full+=m*(L if free(u,v,4) else d)
            j=sum(jetcap.get((n,tuple(r['beta'])),0)*min(S[n,tuple(r['beta'])]['first'][-1],sum(m for u,v,m in r['spherical'] if free(u,v,6))) for r in F.get(n,{}).get('rows',[]))
            jet=j+G.get(n,{}).get('absolute',0)
        return min(full,body4+ker)+jet
    # Native four-plane value with exactly the existing angular, label and involution bounds.
    old_read=projected.load
    def bare(p):
        x=old_read(p)
        if p.name=='A0020-angular-gale-rank.json':return dict(x,rows=[r for r in x['rows'] if r[1]==0])
        return x
    with patch.object(projected,'load',bare):pbody=projected.make('reflected')
    import inspect
    source=inspect.getsource(six.run);hit="        st.enter_context(patch.object(meas,'load',read6));cap,low,initial,cells=measure(prepare,setup)"
    repl="""        st.enter_context(patch.object(meas,'load',read6))
        def pre():
            f,log=prepare()
            def cut(n,stage):
                oldval=f(n,stage);body=log[n,stage][0]
                return min(oldval,bounds(n,stage,False,body))
            return cut,log
        def old0(mode):
            tbl,f=setup(mode)
            def select(stage,details):
                z,a,b=f(stage,details)
                return z,a,{n:min(v,bounds(n,stage,True,pbody(n,stage))) for n,v in b.items()}
            return tbl,select
        cap,low,initial,cells=measure(pre,old0)"""
    assert hit in source;source=source[:source.index('    out=dict(input_sha256')].replace(hit,repl)+"    return cap,low,initial,cells"
    env=dict(six.__dict__);env.update(bounds=bounds,pbody=pbody);exec(source,env);cap,low,initial,cells=env['run'](False)
    assert cap<=old['capacity'] and low<=old['lower']
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),B,J,Q,D,signed,caps,ROOT/'rank_six_complete_allocation.py',ROOT/'five-plane-signed-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells)
    if save:(ROOT/'five-plane-chiral-allocation.json').write_text(json.dumps(data,indent=2)+'\n',encoding='ascii')
    print(cap,low,data['total'],old['lower']-low,'final stage',cells[-1]['spent'],flush=True)
if __name__=='__main__':run_ideal('--save' in sys.argv)
