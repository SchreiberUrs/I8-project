"""Exact covariant basis search for the 14-dimensional FW^2 g04 sector."""
import cubic_descent_engine as c
from tensor_path_plan import plan
import numpy as np,json,time
from pathlib import Path
root=Path(__file__).parent;e=c.e;x=c.x;prime=2147483629
data=np.load(root/'cubic_descent_fit_inputs.npz');n=len(data['flux'])
FF=np.array([c.flux(v) for v in data['flux']]);WW=data['W']
B={p:c.bilinear_value(p) for p in [2,5,6]}

def make_pattern(family,gen):
    p,q=family;degrees=[p,q,4,2,2,2,2]
    for attempt in range(100):
        labs=['']*7;stubs=[i for i,v in enumerate(degrees) for _ in range(v)];gen.shuffle(stubs);edges=[]
        while stubs:
            i=stubs.pop();options=[j for j,k in enumerate(stubs) if k!=i and {i,k} not in ({3,4},{5,6})]
            if not options:break
            j=int(gen.choice(options));k=stubs.pop(j);edges.append(tuple(sorted((i,k))))
        if stubs or len(edges)*2!=sum(degrees):continue
        for j,(a,b) in enumerate(sorted(edges)):
            ch=chr(97+j);labs[a]+=ch;labs[b]+=ch
        return {'family':list(family),'blocks':labs}
    return None

def evaluate(item,F=FF,W=WW):
    p,q=item['family'];b,d,f,u,v,h,j=item['blocks']
    labs=[b,d,'D'+f,'D'+u+v,'D'+h+j];ar=[B[p],B[q],F,W,W]
    path,cost=plan(labs,[a.shape for a in ar],'D',max_elements=6_000_000,max_work=100_000_000)
    x.cache[(','.join(labs)+'->D',tuple(a.shape for a in ar))]=path
    return x.metric_contract(labs,ar,e.eta,output='D')

def insert(v,basis):
    v=np.remainder(v,prime)
    for pivot,b in basis:
        if v[pivot]:v=(v-int(v[pivot])*b)%prime
    nz=np.flatnonzero(v)
    if not len(nz):return False
    pivot=int(nz[0]);v=v*pow(int(v[pivot]),-1,prime)%prime
    basis.append((pivot,v));return True

if __name__=='__main__':
    start=time.time();gen=np.random.default_rng(81134);basis=[];patterns=[];values=[]
    families=[(2,2),(5,5),(2,6),(6,6)]
    for trial in range(10000):
        item=make_pattern(families[trial%len(families)],gen)
        if not item:continue
        try:val=evaluate(item)
        except ValueError:continue
        if insert(val,basis):
            patterns.append(item);values.append(val);print('rank',len(basis),'trial',trial,'sec',time.time()-start,flush=True)
        if len(basis)==14:break
    report={'dimension_bound':14,'rank':len(basis),'patterns':patterns,'prime':prime,
            'pivot_rows':[p for p,v in basis],'seconds':time.time()-start,'maximum_bound':x.maximum_bound}
    (root/'g04_fw2_basis.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    np.savez_compressed(root/'g04_fw2_basis.npz',values=values)
