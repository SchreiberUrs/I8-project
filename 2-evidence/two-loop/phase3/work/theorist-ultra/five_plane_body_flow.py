"""Intersect three-plane incoming restrictions and five-plane outgoing restrictions on the four-plane absolute body."""
from rank_six_complete_allocation import *
import rank_six_complete_allocation as six
def run5(save):
    br=ROOT/'five-plane-four-branches.json';pol=ROOT/'five-plane-polarizations.json'
    B={r['n']:{tuple(mu):[(tuple(beta),d) for beta,d in v] for mu,v in r['rows']} for r in load(br)['arities']}
    reps={r['n']:{tuple(v['beta']):(v['label'],{(a,b):m for a,b,m in v['absolute']}) for v in r['rows']} for r in load(pol)['rows']}
    L={(n,tuple(mu)):l for n,m,mu,l,*_ in load(TRACK/'A0021-lowrank.json')['rows']}
    F=base.Flow;old=load(ROOT/'rank-six-complete-allocation.json');stats={}
    class Joint(F):
        def solve(self):
            original=super().solve();by={j:k for k,j in self.ids.items()};caps=[original];f=F();ends={}
            for i,j,c in self.original:
                u=by[i];v=by[j]
                if isinstance(u,tuple) and u[0]=='mu7':
                    _,mu,a,b=u;n=4+len(mu);t=('out',mu,a,b);f.add(u,t,c)
                    for beta,d in B[n][mu]:
                        entry=reps[n].get(beta)
                        if entry is None:continue
                        l,sp=entry;m=sp.get((a,b),0)
                        if m:
                            sink=('five',beta,a,b);f.add(t,sink,min(l,L[n,mu]*d)*m);ends[sink]=l*m
                elif not (isinstance(u,tuple) and u[0]=='mu' and v=='t'):f.add(u,v,c)
            if not ends:return 0
            for node,c in ends.items():f.add(node,'t',c)
            val=f.solve();stats[original,val]=stats.get((original,val),0)+1
            return min(original,val)
    with patch.object(base,'Flow',Joint),patch.object(six,'measure',lambda a,b:measure(a,b)):
        import inspect
        source=inspect.getsource(six.run)
        cut=source.index("    out=dict(input_sha256")
        source=source[:cut]+"    return cap,low,initial,cells"
        env=dict(six.__dict__);exec(source,env);cap,low,initial,cells=env['run'](False)
    assert cap<=old['capacity'] and low<=old['lower']
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),br,pol,ROOT/'rank_six_complete_allocation.py',ROOT/'rank-six-complete-allocation.json')},capacity=cap,lower=low,upper=old['upper'],periods=old['periods'],total=low+old['upper']+old['periods'],initial=initial,cells=cells,flow_checks=[[a,b,m] for (a,b),m in sorted(stats.items())])
    if save:(ROOT/'five-plane-body-allocation.json').write_text(json.dumps(data,indent=2)+'\n',encoding='ascii')
    print('best',cap,low,data['total'],old['lower']-low,'max body improvement',max(a-b for a,b in stats),flush=True)
if __name__=='__main__':run5('--save' in sys.argv)
