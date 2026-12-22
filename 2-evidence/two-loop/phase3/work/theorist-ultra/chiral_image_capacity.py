"""Intersect each helicity/angular column with its actual restriction image and fixed-fibre chiral parity."""
import rank_three_axial_capacity as base
from rank_three_axial_capacity import *
from unittest.mock import patch
from itertools import groupby
def run(save,mode):
    raw=load(ROOT/'higher-rank-three-ideals.json');ortho=load(ROOT/'orthogonal-chiral-twining.json')
    kernel={(n,tuple(mu)):(L,mm[0][0],mm[0][1]) for n,m,mu,L,mm,rec in raw['rows']}
    U={(r['arity'],tuple(r['shape'])):r['parity_cap'] for r in load(ROOT/'en-kernel-twining.json')['sectors']}
    ls={(n,tuple(mu)):abs(z) for n,mu,L,z,*_ in load(TRACK/'A0020-label-parity.json')['rows']}
    data=price('high-weight');sites={ar['n']:ar['label'] for ar in load(ROOT/'rank-three-branch-atlas.json')['rows']}
    idx={tuple(v):j for j,v in enumerate(data['spherical_types'])};spin={tuple(mu):v for mu,v in data['spinor_shapes']}
    st={tuple(mu):z for mu,z,*_ in load(ROOT/'spin7-fibre-twining.json')['rows']}
    bt={(ar['n'],tuple(mu)):(d,t) for ar in ortho['rows'] for mu,d,t in ar['rows']}
    class ImageFlow(Flow):
        def __init__(self):super().__init__();self.linked=set()
        def add(self,a,b,cap):
            if isinstance(a,tuple) and a[0]=='b7' and b[0]=='mu7':
                _,j,u,v,k=a;_,mu,uu,vv=b;assert (u,v)==(uu,vv);n=4+len(mu)
                key=(n,mu);g=idx[u,v];i=spin[mu][g];L,K,D=kernel[key];im=L-K
                tot=im*i
                if key in ls:
                    z=ls[key];A=(L+z)//2;B=L-A;lim=U[key];t=st[mu][g];ds,ts=bt[key]
                    lo=max(0,K-B,K-lim);hi=min(K,A,lim);assert lo<=hi
                    tot=(im*i+max(abs(z+K-2*h) for h in (lo,hi))*abs(t))//2
                    if mode!='image':
                        cap=min(cap,sites[n][j]*(ds[j]*i+abs(ts[j]*t))//2)
                if mode!='fibre':
                    c=('image',mu,u,v)
                    if b not in self.linked:super().add(c,b,tot);self.linked.add(b)
                    b=c
            super().add(a,b,cap)
    prev=load(ROOT/'rank-three-axial-allocation.json');full=load(ROOT/'parity-kernel-allocation-reflected.json')
    with patch.object(base,'Flow',ImageFlow):
        f,log=prepare();_,old=setup('reflected')
        @cache
        def level(n,stage):
            a,b,c=old(stage,True);return min(b[n],f(n,stage)),c.get(n,0)
        stages={n:[] for n in range(4,10)}
        def cost():
            data={n:level(n,tuple(sorted(s))) for n,s in stages.items()}
            return min(int(k>=4)+sum(v[0] if n<=k else v[1] for n,v in data.items()) for k in range(3,10)),data
        rem,vals=cost();cap=rem;low=0.;cells=[]
        for rate,grp in groupby(full['all_stages'],lambda x:x[0]):
            events=[]
            for p,n,r,w,t,tag in grp:stages[n].append((r,w,t));events.append([n,r,w,t])
            now,vals=cost();assert now<=rem
            if now<rem:
                low+=(rem-now)*rate;cells.append(dict(tariff=rate,events=events,spent=rem-now,residual=now,by_arity=vals))
            rem=now
            if not rem:break
        assert not rem and cap<=prev['capacity'] and low<=prev['lower']+1
        out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'rank_three_axial_capacity.py',ROOT/'rank-three-axial-allocation.json',ROOT/'higher-rank-three-ideals.json',ROOT/'orthogonal-chiral-twining.json')},mode=mode,capacity=cap,lower=low,upper=prev['upper'],periods=prev['periods'],total=low+prev['upper']+prev['periods'],cells=cells)
    if save:(ROOT/('chiral-image-allocation-'+mode+'.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(mode,cap,low,out['total'],prev['lower']-low,flush=True)
if __name__=='__main__':run('--save' in sys.argv,next((s for s in sys.argv[1:] if s in ('image','fibre','joint')),'joint'))
