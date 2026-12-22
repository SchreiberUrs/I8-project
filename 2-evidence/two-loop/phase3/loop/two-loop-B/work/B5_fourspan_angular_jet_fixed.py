"""Joint extremal first-normal and leading value tests for 110 and 310."""
from itertools import product
from functools import cache
import sys
import numpy as np
import B5_fourspan_mixed as M
import B5_sixplane_raw as A
from seven_gram_crossed_cartan import exterior_row
E=M.L.E;P=M.P
def frames(seed):
    rng=np.random.default_rng(seed)
    from geometric_trace_map import rr
    while True:
        z=rng.integers(0,P,(7,7));r,c,_=rr(np.column_stack((z,np.eye(7,dtype=np.int64))),P)
        if c[:7]==list(range(7)):break
    y=r[:,7:].T;la=z[:2];ti=y[[6,5]]
    b=rng.integers(0,P,7);b[-1]=-sum(b[:-1])%P
    def partner(h,a):
        v=np.zeros_like(h)
        for j in range(7):
            if h[0,j]:v[1,j]=int(a[j])*pow(int(h[0,j]),-1,P)%P
            else:v[0,j]=-int(a[j])*pow(int(h[1,j]),-1,P)%P
        return v
    d=partner(la,b);t=partner(ti,b)
    # det(lambda,d)=a and det(t,tilde)=-a, so every little block remains primitive.
    aa=d@z.T%P;bb=t@y.T%P
    H=np.zeros((7,7),dtype=np.int64);G=H.copy()
    H[:2]=aa;H[:,:2]=aa.T;G[[6,5]]=bb;G[:,[6,5]]=bb.T
    assert np.array_equal(H[:2],aa) and np.array_equal(G[[6,5]],bb)
    Z=np.zeros((14,14),dtype=np.int64);D=Z.copy()
    Z[:7,::2]=z;Z[7:,1::2]=y
    D[:7,1::2]=H@y%P;D[7:,::2]=G@z%P
    return Z,D
@cache
def tab(seed,ids):
    z,d=frames(seed);q=z[list(ids)];qp=d[list(ids)]
    v=exterior_row(q);xp=0
    for i in range(len(q)):
        w=q.copy();w[i]=qp[i];xp=xp+exterior_row(w)
    return v,xp%P
class Jet:
    def __init__(self,nu,eps,N=8,seed0=72312):
        self.n=N;self.eps=eps;self.nu=nu;self.groups=[]
        base=(0,1,13,12)
        rank=[2+sum(t>0 for t in eps[:i]) if e>0 else 11-sum(t<0 for t in eps[:i]) for i,e in enumerate(eps)]
        self.groups=[base+tuple(rank[i] for i,h in enumerate(nu) if h>j) for j in range(nu[0])]
        self.groups += [base,((0,1),(13,12))]
        mats={}
        for j,v in enumerate(E.fibre(nu)):
            for k,c in E.higher(E.higher(E.extreme(v,eps))).items():mats.setdefault(k,{})[j]=c
        z=next((row for row in mats.values() if row),{});self.spin=np.array([z.get(j,0) for j in range(len(E.fibre(nu)))])
        self.values={}
        for j,g in enumerate(self.groups):
            a=g if j+1==len(self.groups) else [g]
            blocks=[[tab(seed,ids) for ids in a] for seed in range(seed0,seed0+N)]
            self.values[j]=tuple(np.array([sum(v[k] for v in row)%P for row in blocks],dtype=np.int32).T for k in (0,1))
    def row(self,c,derivative=True):
        nodes,num,masses=c
        # For a four-column type the node label also applies to column number three.
        ns=[i if i<self.nu[0] else self.nu[0]+int(not v[0]) for i,v in enumerate(nodes)]
        terms={}
        for b in product((0,1),repeat=num):
            seq=[];s=(-1)**sum(b)
            for h,(_,_,closed,slots) in zip(ns,nodes):
                v=[2*k+i for k in closed for i in (0,1)]+[2*k+(b[e]^f) for e,f,k in slots]
                if len(set(v))<len(v):break
                s*=A.sg(v);seq.append((h,tuple(sorted(v))))
            else:
                key=tuple(seq);terms[key]=terms.get(key,0)+s
        out=np.zeros(self.n,dtype=np.int64)
        for seq,c0 in terms.items():
            if not c0:continue
            # A single row crosses chirality to first order. Drop components with two deficits.
            odd=[]
            for i,(h,v) in enumerate(seq):
                if h==self.nu[0]+1:
                    delta=min(sum(j%2==0 for j in v),sum(j%2==1 for j in v))
                else:
                    l=sum(j<7 for j in self.groups[h]);delta=abs(sum(j%2==0 for j in v)-l)
                if delta:odd.extend([i]*delta)
            if len(odd)!=int(derivative):continue
            v=1
            for i,(h,seq0) in enumerate(seq):
                ids,s=A.index(seq0);v=v*(self.values[h][int(i in odd)][ids]*s[:,None]%P)%P
            for e in masses:
                ids,s=A.index(tuple(2*q+f for q in sorted(e) for f in (0,1)))
                v=v*(self.values[self.nu[0]][0][ids]*s[:,None]%P)%P
            out=(out+c0*v.sum(axis=0))%P
        out=out*((-1)**len(masses))%P
        return self.spin[:,None]*out[None,:]%P if derivative else out
def run(nu,N,L):
    J=Jet(nu,(1,1,1) if nu==(1,1,0) else (1,-1,1))
    from B5_fourspan_joint import retarget
    spec=M.exts[M.order.index(nu)].split(',')[0];e=tuple(1 if x=='p' else -1 for x in spec)
    control=Jet(nu,e,2,62241);tabs=M.F.fixture(2)
    rc=__import__('json').loads((M.F.root/('B5-4D-'+''.join(map(str,nu))+'-'+spec+'.json')).read_bytes())
    for c0 in [v['tensor'] for v in rc['columns']]:
        c=retarget(nu,c0,e);ab=M.F.evaluate(M.F.terms(c),c[2],tabs)
        assert np.array_equal(control.row(c0,False),ab),(c0,control.row(c0,False),ab)
    base=M.Mixed.evaluate
    def both(self,c):
        return np.column_stack((base(self,c),J.row(c)))
    M.Mixed.evaluate=both
    try:return M.run(nu,N,L,prefix='B5-4D-jet1-')
    finally:M.Mixed.evaluate=base
if __name__=='__main__':
    for spec in sys.argv[1:]:
        v,n,k=spec.split(':');print(run(tuple(map(int,v)),int(n),int(k)),flush=True)
