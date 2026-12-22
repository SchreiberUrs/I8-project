"""Finite normal-jet upper bound for eleven-dimensional weight-20 seven-point contacts."""
from functools import cache
from collections import Counter
from itertools import permutations,product
import json
import seven_fiveplane_flags as F
def trim(mu):return tuple(x for x in mu if x)
@cache
def char(lam,k):
    if not k:return Counter({(0,0,0):1}) if not lam else Counter()
    if len(lam)>k:return Counter()
    l=lam+(0,)*(k-len(lam));j=(0,1,2,2,1,0)[k-1];sg=1 if k<=3 else -1;z=Counter()
    for t in product(*(range(b,a+1) for a,b in zip(l,l[1:]))):
        n=sum(l)-sum(t)
        for key,c in char(trim(t),k-1).items():
            w=list(key);w[j]+=sg*n;z[tuple(w)]+=c
    return z
def mult(lam,nu):
    ch=char(lam,6);rho=(3,2,1);z=0
    for g in permutations(range(3)):
        par=(-1)**sum(x>y for i,x in enumerate(g) for y in g[i+1:])
        for s in product((-1,1),repeat=3):
            w=tuple(nu[i]+rho[i]-s[i]*rho[g[i]] for i in range(3))
            z+=par*s[0]*s[1]*s[2]*ch[w]
    assert z>=0
    return z
def rows(w,alt):
    end='-all-alt' if alt else '-all'
    data=json.loads((F.root/f'seven-fiveplane-koszul-{w}{end}.json').read_text())
    out=Counter();details=[]
    for r in data['filtration']:
        nu=tuple(r['nu']);q=r['q'];j=r['d']
        t=[z for z in data['terms'] if z['nu']==list(nu) and z['q']==q]
        diag=sum(z['dim'] for z in t if z['j']==z['k'])
        if not diag:continue
        if j:
            for k,h in r['terms']:
                a=w-8-k-q;f=F.bott((a,a,q,q)+nu) if a>=q else None
                assert not h or not h[0]
                assert f==(None if h is None else (h[0]+j,tuple(h[1])))
            # The row is an acyclic twisted regular Koszul resolution, so k=j>0 contributes nothing.
            continue
        # Ordinary row has positive-k sections only if a>=q. Exactness at
        # these k follows if all twists are acyclic. If no positive terms
        # survive the chosen symmetry, k=0 is already an upper bound.
        pos=[z for z in t if z['j']==0 and z['k'] and z['dim']]
        if not pos:dim=diag
        elif all(h is None or not h[0] for k,h in r['terms']):
            dim=sum((-1)**z['k']*z['dim'] for z in t if z['j']==0)
        else:dim=diag
        assert 0<=dim<=diag
        if dim:out[nu]+=dim;details.append([nu,q,dim])
    return out,details
def run():
    f,fd=rows(14,True);g,gd=rows(8,False);zero=(0,0,0)
    assert g=={zero:1}
    groups=[('vector',[(4,)*b+(2,) for b in range(6)],f),('scalar',[(4,)*b for b in range(7)],g),('20prime',[(4,)*b+(2,2) for b in range(5)],g)]
    out={}
    for name,types,ds in groups:
        out[name]=[dict(gl6=t,terms=[(n,mult(t,n),num) for n,num in ds.items() if mult(t,n)],bound=sum(num*mult(t,n) for n,num in ds.items())) for t in types]
    total={k:sum(r['bound'] for r in rec) for k,rec in out.items()}
    assert total=={'vector':2,'scalar':4,'20prime':3}
    dat=dict(upper=total,kernel_bound=sum(total.values()),branching=out,first_ordinary=fd,second_ordinary=gd)
    (F.root/'seven-sixspan-hidden-contacts.json').write_text(json.dumps(dat))
    print(dat['upper'],'kernel at most',sum(total.values()),flush=True)
if __name__=='__main__':run()
