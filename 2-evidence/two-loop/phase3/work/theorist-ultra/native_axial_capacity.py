"""Native eight-plane angular body with its intrinsic three-plane helicity and four-plane label components."""
from rank_three_axial_capacity import Flow
from projected_jet_capacity import *
from parity_kernel_capacity import resolved
def prepare():
    base=make('reflected');intr={r['n']:r for r in load(ROOT/'native-axial-bodies.json')['rows']}
    atlas={v['n']:v for v in load(ROOT/'rank-three-branch-atlas.json')['rows']}
    raw=load(TRACK/'A0020-angular-gale-rank.json')['rows']
    grades={(tuple(mu),tuple(nu)):v for mu,nu,v in load(ROOT/'angular-jet-factors.json')['rows']}
    signed={(tuple(mu),tuple(nu)):tr for mu,nu,v,tr in load(ROOT/'angular-orientation-traces.json')['rows']}
    en={(n,m,tuple(mu)):(L,D) for n,m,mu,L,I,S,diag,neg,r,D,*_ in price('rank-three-syzygies')['rows']}
    signs={(v['arity'],tuple(v['shape'])):v['parity_cap'] for v in load(ROOT/'en-kernel-twining.json')['sectors']}
    lab={(n,tuple(mu)):(L+abs(z))//2 for n,mu,L,z,*_ in load(TRACK/'A0020-label-parity.json')['rows']}
    branch={}
    # Angular m=4,5,6 bodies can have Schur shapes absent from the absolute nine-plane table.
    from three_plane_jet_fibres import branching
    for n in range(4,10):
        bb=[tuple(x) for x in atlas[n]['beta']];mu=sorted({tuple(x[3]) for x in raw if x[0]==n and x[1]==0 and x[6] and x[-1]})
        if mu:
            A=branching(n-4,mu,bb);branch[n]={v:A[j].tolist() for j,v in enumerate(mu)}
        else:branch[n]={}
    @cache
    def budget(n,stage):
        f=Flow();oldbody=0;rr=intr[n];labels=rr['labels'];reach=lambda l,k:any(r>=k and w<=l and not t for r,w,t in stage)
        for a,l,c in rr['rows']:
            if a not in (0,2,4) or reach(l,3):continue
            for j,i in enumerate(c):f.add('s',('y',a,l,j),labels[j]*i)
        for nn,j,m,mu,nu,old,l,L,c,t,I in raw:
            if nn!=n or j or not I or not L:continue
            mu=tuple(mu);A=('body',mu);Z=('kernel',mu);aa=abs(sum(mu)-4*(n-4))//2
            u=L;d=en.get((n,m,mu),(L,L))[1];v=d;fi=2*m==12 and mu==tuple(8-i for i in reversed(mu))
            if fi:u=min(L,lab.get((n,mu),L));v=min(u,d,signs.get((n,mu),d))
            den=grades[mu,()];tr=signed.get((mu,()),[0]*5);J=K=jt=kt=row=0
            for h,i in enumerate(den):
                ell=2*h+2
                if not i or reach(ell,4):continue
                free=not reach(ell,3);K+=i;kt+=tr[h];J+=free*i;jt+=free*tr[h];row+=i*(u if free else v)
                node=('out',mu,ell);part=i*v;cap=i*u if free else part
                if fi and (mu,()) in signed and (n,mu) in lab:
                    part=min(part,resolved(L,2*u-L,d,v,0,0,i,tr[h]));cap=min(cap,(L*i+abs((2*u-L)*tr[h]))//2) if free else part
                f.add(Z,node,part);f.add(node,A,cap)
                if free:
                    for t0,d0 in enumerate(branch[n][mu]):
                        f.add(('y',aa,ell,t0),node,d0*i*labels[t0])
            kernel=v*K
            if fi and (mu,()) in signed and (n,mu) in lab:
                row=min(row,resolved(L,2*u-L,d,v,J,jt,K,kt));kernel=min(kernel,resolved(L,2*u-L,d,v,0,0,K,kt))
            f.add('s',Z,kernel);f.add(A,'t',row);oldbody+=row
        remain=f.solve()+base(n,stage)-oldbody;assert 0<=remain<=base(n,stage)
        return remain
    return budget
def run(save):
    from rank_three_axial_capacity import prepare as absolute
    from parity_kernel_capacity import setup
    from itertools import groupby
    orig=load(ROOT/'rank-three-axial-allocation.json');base=load(ROOT/'parity-kernel-allocation-reflected.json');ab,_=absolute(True);ang=prepare();_,old=setup('reflected')
    seen={n:[] for n in range(4,10)}
    @cache
    def level(n,stage):
        _,a,b=old(stage,True);return min(a[n],ab(n,stage)),min(b.get(n,0),ang(n,stage)),b.get(n,0)
    def cost():
        r={n:level(n,tuple(sorted(x))) for n,x in seen.items()}
        def cut(k,ix):return int(k>=4)+sum(v[0] if n<=k else v[ix] for n,v in r.items())
        return min(cut(k,1) for k in range(3,10)),min(cut(k,2) for k in range(3,10)),r
    rem,prev,_=cost();cap=rem;prior=prev;low=oldprice=0.;cells=[]
    for rate,g in groupby(base['all_stages'],key=lambda v:v[0]):
        q=[]
        for p,n,r,w,t,tag in g:seen[n].append((r,w,t));q.append([n,r,w,t])
        v,u,info=cost();assert v<=rem and u<=prev and v<=u
        if v<rem or u<prev:
            low+=(rem-v)*rate;oldprice+=(prev-u)*rate;cells.append(dict(rate=rate,events=q,spent=rem-v,residual=v,previous_residual=u,by_arity=info))
        rem=v;prev=u
        if not prev:break
    assert rem==0 and prev==0 and prior==orig['capacity'] and abs(oldprice-orig['lower'])<2
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'native-axial-bodies.json',ROOT/'rank-three-axial-allocation.json',ROOT/'rank_three_axial_capacity.py',ROOT/'projected_jet_capacity.py',ROOT/'angular-jet-factors.json',ROOT/'angular-orientation-traces.json')},capacity=cap,lower=low,upper=orig['upper'],periods=orig['periods'],total=low+orig['upper']+orig['periods'],saving=oldprice-low,cells=cells)
    if save:(ROOT/'native-axial-allocation.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(cap,z['total'],z['saving'],flush=True)
if __name__=='__main__':run('--save' in sys.argv)
