"""Joint dimension of a four-plane body and its three-plane restrictions, resolved by common normal and label types."""
from parity_kernel_capacity import *
from positive_jet_capacity import make
from collections import deque
class Flow:
    def __init__(self):
        self.ids={};self.adj=[];self.original=[]
    def index(self,u):
        if u not in self.ids:
            self.ids[u]=len(self.adj);self.adj.append([])
        return self.ids[u]
    def add(self,x,y,c):
        if c<=0:return
        i=self.index(x);j=self.index(y);a=[j,c,None];b=[i,0,a];a[2]=b;self.adj[i].append(a);self.adj[j].append(b);self.original.append((i,j,c))
    def solve(self):
        s=self.index('s');t=self.index('t');val=0
        while True:
            dep=[-1]*len(self.adj);dep[s]=0;q=deque([s])
            while q:
                i=q.popleft()
                for j,c,b in self.adj[i]:
                    if c and dep[j]<0:dep[j]=dep[i]+1;q.append(j)
            if dep[t]<0:
                cut=sum(c for i,j,c in self.original if dep[i]>=0 and dep[j]<0)
                assert cut==val
                return val
            ix=[0]*len(dep)
            def send(i,amount):
                if i==t:return amount
                while ix[i]<len(self.adj[i]):
                    a=self.adj[i][ix[i]];j,c,back=a
                    if c and dep[j]==dep[i]+1:
                        f=send(j,min(c,amount))
                        if f:a[1]-=f;back[1]+=f;return f
                    ix[i]+=1
                return 0
            while True:
                v=send(s,10**25)
                if not v:break
                val+=v
def prepare(diagonal=False,pooled=False):
    atlas={v['n']:v for v in load(ROOT/'rank-three-branch-atlas.json')['rows']};grades=price('high-weight')['spherical_types']
    spin={tuple(mu):v for mu,v in price('high-weight')['spinor_shapes']};st={tuple(mu):v for mu,v,*_ in load(ROOT/'spin7-fibre-twining.json')['rows']}
    Ltr={(n,tuple(mu)):abs(z) for n,mu,L,z,*_ in load(TRACK/'A0020-label-parity.json')['rows']}
    kr={(n,m,tuple(mu)):(D,pk,bl) for n,m,mu,D,pk,bl in price('support')['even_label_kernel']}
    kb={(z['arity'],tuple(z['shape'])):z['parity_cap'] for z in load(ROOT/'en-kernel-twining.json')['sectors']}
    rows=load(TRACK/'A0021-lowrank.json')['rows'];prior=price('three-parity')['rows']
    jet=make('reflected');log={}
    @cache
    def budget(n,stage):
        al=atlas[n];labels=al['label'];mus={tuple(mu):v for mu,v in al['schur']};f=Flow();inf=10**18
        gg=lambda a,b,q:all(r<q or w>a or w+t>a+b for r,w,t in stage)
        # Source is the rank-three physical family plus a lift of its entire rank-three kernel.
        cap8={(a,b):cap for a,b,d,tr,cap in prior[str(n)]['spherical_and_twined']}
        for a,b,conn,tr in al['spherical']:
            if not gg(a,b,3):continue
            x=('s8',a,b);f.add('s',x,cap8[a,b])
            for j,(v,t,Lb) in enumerate(zip(conn,tr,labels)):
                if not v or not Lb:continue
                node=('b8',j,a,b);f.add(x,node,Lb*((v+abs(t))//2))
                if pooled:f.add(node,'common',inf)
                for u,vv in grades:
                    if (not diagonal or (a,b)==(u,vv)) and a>=u>=b>=vv and gg(u,vv,3):f.add(node,('b7',j,u,vv),inf)
        for nn,m,mu,L,I,S,orig,sing in rows:
            if nn!=n:continue
            mu=tuple(mu);D,pk,blind=kr[n,m,mu];A=('mu',mu);Z=('ker',mu);J=K=0
            fixed=2*m==12 and mu==tuple(8-v for v in reversed(mu));tw=kb.get((n,mu),D)
            if fixed:trace=st[mu];z=Ltr[n,mu]
            jt=kt=0
            for g,((u,v),i) in enumerate(zip(grades,spin[mu])):
                if not i or not gg(u,v,4):continue
                free=gg(u,v,3);K+=i;J+=i*free
                if fixed:kt+=trace[g];jt+=trace[g]*free
                p=D*i;c=L*i if free else p
                if fixed:
                    p=min(p,resolved(L,z,D,tw,0,0,i,trace[g]));c=min(c,(L*i+abs(z*trace[g]))//2) if free else p
                node=('mu7',mu,u,v);f.add(Z,node,p);f.add(node,A,c)
                if not free:continue
                if pooled:f.add('common',node,inf)
                for j,(d,Lb) in enumerate(zip(mus[mu],labels)):
                    if d and Lb:f.add(('b7',j,u,v),node,d*Lb*i)
            body=min(orig,L*K,D*K+(L-D)*J,blind+L*(J-S))
            # The older blind+L*(J-S) estimate presupposes the unavoidable singlet: every menu keeps (0,0).
            if fixed:
                pk=min(pk,resolved(L,z,D,tw,0,0,I,sum(trace)))
                body=min(body,resolved(L,z,D,tw,J,jt,K,kt))
            f.add('s',Z,pk);f.add(A,'t',body)
        value=f.solve();total=value+jet(n,stage);log[n,stage]=(value,total);return total
    return budget,log
def run(save,diagonal=False,pooled=False):
    full=load(ROOT/'parity-kernel-allocation-reflected.json');period=load(ROOT/'common-ordinary-periods.json')
    f,log=prepare(diagonal,pooled)
    import arity_filtered_allocation as sched
    from itertools import groupby
    _,old=setup('reflected')
    @cache
    def level(n,stage):
        a,b,c=old(stage,True);return min(b[n],f(n,stage)),c.get(n,0),b[n]
    s={n:[] for n in range(4,10)}
    def cost():
        r={n:level(n,tuple(sorted(v))) for n,v in s.items()}
        def cut(i,k):
            return int(k>=4)+sum(v[i] for n,v in r.items() if n<=k)+sum(v[1] for n,v in r.items() if n>k)
        return min(cut(0,k) for k in range(3,10)),min(cut(2,k) for k in range(3,10)),r
    cap,oldcap,_=cost();rem=cap;oldrem=oldcap;low=prev=0.;cells=[]
    for rate,group in groupby(full['all_stages'],key=lambda x:x[0]):
        offers=[]
        for p,n,r,w,t,tag in group:s[n].append((r,w,t));offers.append([n,r,w,t])
        now,then,info=cost();assert now<=rem and then<=oldrem and now<=then
        if now<rem or then<oldrem:
            cells.append(dict(tariff=rate,events=offers,residual=now,original_residual=then,spent=rem-now,by_arity=info))
            low+=(rem-now)*rate;prev+=(oldrem-then)*rate
        rem=now;oldrem=then
        if not oldrem:break
    assert not rem and not oldrem and abs(prev-full['lower'])<2 and oldcap==full['starting_capacity']
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),ROOT/'rank-three-branch-atlas.json',ROOT/'common-ordinary-periods.json',ROOT/'parity-kernel-allocation-reflected.json',ROOT/'parity_kernel_capacity.py',ROOT/'spin7-fibre-twining.json',ROOT/'en-kernel-twining.json')},pooled_intrinsic=pooled,equal_type_filtration=diagonal,capacity=cap,old_capacity=oldcap,lower=low,upper=period['upper'],periods=period['periods'],total=low+period['upper']+period['periods'],savings=prev-low,cells=cells)
    if save:(ROOT/('rank-three-pooled-allocation.json' if pooled else 'rank-three-filtered-allocation.json' if diagonal else 'rank-three-compatible-allocation.json')).write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print(cap,oldcap,low,out['total'],out['savings'],list((n,f(n,())) for n in range(4,10)),flush=True)
if __name__=='__main__':run('--save' in sys.argv,'--diagonal' in sys.argv,'--pooled' in sys.argv)
