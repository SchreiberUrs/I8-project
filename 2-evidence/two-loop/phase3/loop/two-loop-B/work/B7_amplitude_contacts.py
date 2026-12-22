"""Howe label decomposition of the homogeneous ordinary sixteen-charge contact on the isotropic amplitude quadric."""
from B7_ghost_torus import *
from itertools import permutations,product
from functools import cache
from math import factorial,prod,comb
from collections import Counter
def par(pi):return (-1)**sum(x>y for i,x in enumerate(pi) for y in pi[i+1:])
def o5(a,b,cyc):
    h=[1]+[0]*(a+1)
    for j,sg in cyc:
        for k in range(j,len(h)):h[k]+=sg*h[k-j]
    def u(j):return h[j] if j>=0 else 0
    return (u(a)-u(a-2))*(u(b)-u(b-4))-(u(a+1)-u(a-3))*(u(b-1)-u(b-3))
def bare(ws,ds,D,eps,b,keep=True,perm_mode='complete'):
    n=len(ws);out=Counter();tot=0
    for pi in permutations(range(n)):
        if any(ws[i]!=ws[j] or ds[i]!=ds[j] for i,j in enumerate(pi)) or perm_mode=='labelled' and pi!=tuple(range(n)):continue
        cycles=[];seen=set()
        for i in range(n):
            if i in seen:continue
            t=[];v=i
            while v not in seen:t.append(v);seen.add(v);v=pi[v]
            cycles.append(tuple(t))
        for sg in product((-1,1),repeat=n):
            det=par(pi)*prod(sg);cy=tuple((len(c),prod(sg[i] for i in c)*det**len(c)) for c in cycles)
            v=o5(D-8,b,cy);v*=det**(D+eps)*prod(s**(w+d) for s,w,d in zip(sg,ws,ds))
            # Moving the extracted u_i^d factors gives only the reflection weights above.
            # The constant z polynomials in equal slots undergo the same slot permutations.
            typ=tuple(sorted((ws[c[0]],len(c)) for c in cycles))
            out[typ]+=v;tot+=1
    return out,tot
class Amplitude(Torus):
    @cache
    def exterior16(self,j):
        ps=list(product((-1,1),repeat=4));e=[np.ones(len(self.nodes),np.int64)]+[np.zeros(len(self.nodes),np.int64) for k in range(j)]
        for wt in ps:
            x=self.root[(self.nodes@np.array(wt))%self.L]
            for k in range(j,0,-1):e[k]=(e[k]+x*e[k-1])%self.p
        return e[j]
    @cache
    def half(self,parity):
        return self.b4((3,1,1,1)) if parity%2 else (self.b4((2,2,2,0))+self.b4((4,0,0,0)))%self.p
    @cache
    def screen(self,b,eps):
        u=self.exterior16(8-b)*self.half(eps-b)%self.p
        if b<8:u=(u-self.exterior16(7-b)*self.half(eps-b-1))%self.p
        return u
    def measure_amp(self,b,eps,typ):
        v=self.weight*self.screen(b,eps)%self.p
        for w,j in typ:v=v*self.harmonic_sum(w,j)%self.p
        return int(v.sum()%self.p)
def compute(ws,ds,tot=20,perm_mode='complete'):
    D=tot-sum(ds);eps=(sum(ws)+tot)%2;result=[];L=31
    if D<8:return dict(w=ws,first=ds,D=D,by_b=[],dimension=0)
    while 2*L<=14+2*sum(ws)+4+8 or not isprime(L):L+=2
    for b in range(min(8,D-8)+1):
        m,fac=bare(ws,ds,D,eps,b,perm_mode=perm_mode);mod=1;res=0;ps=[];p=L*(10000000//L)+1
        bound=o5(D-8,b,[(1,1)]*5)*128*(comb(16,8-b)+comb(16,7-b) if b<8 else comb(16,0))*prod(comb(8+w,8) for w in ws)
        while mod<=bound:
            while not isprime(p):p+=L
            T=torus(L,p);v=sum(t*T.measure_amp(b,eps,s) for s,t in m.items() if t)*pow(fac,-1,p)%p
            res+=mod*((v-res)*pow(mod,-1,p)%p);ps.append(p);mod*=p;p+=L
        assert 0<=res<=bound
        result.append(dict(b=b,dimension=res,primes=ps,label_traces=[(s,t) for s,t in m.items() if t]))
    return dict(w=ws,first=ds,D=D,parity=eps,by_b=result,dimension=sum(t['dimension'] for t in result))
@cache
def torus(L,p):return Amplitude(L,p)
if __name__=='__main__':
    import sys
    out=[]
    for st in sys.argv[1:]:
        w=tuple(map(int,st));d=tuple(max(0,2-k) for k in w);c=compute(w,d);out.append(c)
        print(w,c['D'],c['dimension'],[(t['b'],t['dimension']) for t in c['by_b']],flush=True)
    p=R/('B7-amplitude-contacts-'+'-'.join(sys.argv[1:])+'.json');p.write_text(json.dumps(dict(data=out,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),R/'B7_ghost_torus.py')}),separators=(',',':'))+'\n')
    print(sha256(p.read_bytes()).hexdigest())
