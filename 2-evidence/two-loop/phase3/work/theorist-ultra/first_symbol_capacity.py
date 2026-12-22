"""Separate the four-plane bodies of order at least two and the intrinsic first symbol within the pure three-plane kernel."""
import rank_three_axial_capacity as base
from rank_three_axial_capacity import *
from unittest.mock import patch
from itertools import groupby
def run(save,kind):
    raw=load(ROOT/'higher-rank-three-ideals.json')
    deep={(n,tuple(mu)):mm[1][1] for n,m,mu,L,mm,rec in raw['rows']}
    first={ar['n']:ar for ar in load(ROOT/'first-axial-symbol.json')['rows']}
    branch={(ar['n'],tuple(mu)):v for ar in load(ROOT/'rank-three-branch-atlas.json')['rows'] for mu,v in ar['schur']}
    data=price('high-weight');idx={tuple(v):k for k,v in enumerate(data['spherical_types'])};spin={tuple(mu):v for mu,v in data['spinor_shapes']}
    def key(a,i):return isinstance(a,tuple) and a[0]==i
    class FirstFlow(Flow):
        def __init__(self):super().__init__();self.ks={};self.per={};self.arity=None
        def add(self,a,b,cap):
            if a=='s' and key(b,'ker'):
                mu=b[1];self.ks[mu]=cap;self.arity=4+len(mu);return
            if key(a,'ker') and key(b,'mu7'):
                _,mu,u,v=b;self.per[mu,u,v]=cap;return
            super().add(a,b,cap)
        def solve(self):
            n=self.arity;ar=first[n];L=ar['labels'];src=defaultdict(list)
            for u,v,h,co in ar['rows']:
                if h>4:continue
                for j,d in enumerate(co):
                    if d and L[j]:
                        p=('j1',u,v,h,j);super().add('s',p,L[j]*d);src[u,v,h].append((j,p))
            pool=set()
            for (mu,u,v),p in self.per.items():
                if not p:continue
                h=abs(sum(mu)-4*(n-4))//2;i=spin[mu][idx[u,v]];d=deep[n,mu];w=self.ks[mu]
                if kind=='pool':node=('kin',mu);dest=('ker',mu);super().add(dest,('mu7',mu,u,v),p)
                else:node=('level',mu,u,v);super().add(node,('mu7',mu,u,v),p)
                cap=min(p,d*i)
                if cap:
                    super().add(('deep',mu),node,cap)
                    if ('d',mu) not in pool:super().add('s',('deep',mu),w);pool.add(('d',mu))
                if kind=='pool' and mu not in pool:super().add(node,dest,w);pool.add(mu)
                for j,f in src[u,v,h]:
                    z=branch[n,mu][j];super().add(f,node,L[j]*z*i)
            return super().solve()
    prev=load(ROOT/'rank-three-axial-allocation.json');original=load(ROOT/'parity-kernel-allocation-reflected.json')
    with patch.object(base,'Flow',FirstFlow):
        f,log=prepare();_,old=setup('reflected')
        @cache
        def level(n,stage):
            a,b,c=old(stage,True);return min(b[n],f(n,stage)),c.get(n,0)
        stages={n:[] for n in range(4,10)}
        def cost():
            t={n:level(n,tuple(sorted(v))) for n,v in stages.items()}
            return min(int(k>=4)+sum(v[0] if n<=k else v[1] for n,v in t.items()) for k in range(3,10)),t
        rem,vals=cost();cap=rem;low=0.;cells=[];oldrem=prev['capacity'];rem=min(rem,oldrem);cap=rem;hist={a['tariff']:a['residual'] for a in prev['cells']}
        for rate,grp in groupby(original['all_stages'],lambda x:x[0]):
            events=[]
            for p,n,r,w,t,tag in grp:stages[n].append((r,w,t));events.append([n,r,w,t])
            now,vals=cost();oldrem=hist.get(rate,oldrem);now=min(now,oldrem);assert now<=rem
            if now<rem:
                low+=(rem-now)*rate;cells.append(dict(tariff=rate,events=events,spent=rem-now,residual=now,by_arity=vals))
            rem=now
            if not rem:break
        assert not rem and low<=prev['lower']+1
        out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'rank_three_axial_capacity.py',ROOT/'rank-three-axial-allocation.json',ROOT/'higher-rank-three-ideals.json',ROOT/'first-axial-symbol.json')},mode=kind,capacity=cap,lower=low,upper=prev['upper'],periods=prev['periods'],total=low+prev['upper']+prev['periods'],cells=cells)
    if save:(ROOT/('first-symbol-allocation-'+kind+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(kind,cap,low,out['total'],prev['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv,'pool' if 'pool' in sys.argv else 'angular')
