"""Covariant basis search for the 70-dimensional rho^2 W g04 sector.

Odd inputs are fully polarized. This is an algebraic, no-spacetime-derivative
sector; it is not by itself the complete spinorial cohomology.
"""
import cubic_descent_engine as c
from tensor_path_plan import plan
import numpy as np,json,time
from pathlib import Path
root=Path(__file__).parent;e=c.e;x=c.x;prime=2147483629
M={};B={p:c.bilinear_value(p) for p in [2,5,6]}

def inputs():
    path=root/'g04_rho2w_inputs.npz'
    if not path.exists():
        rr=[];ww=[]
        for i in range(90):
            rr.append([c.fermion(3000+3*i),c.fermion(3001+3*i)]);ww.append(c.weyl(3002+3*i))
        np.savez_compressed(path,rho=rr,W=ww)
    data=np.load(path);return data['rho'],data['W']

def mixed(r,RR,cache=True):
    if cache and r in M:return M[r]
    out=np.einsum('...j,DHabj->DH...ab',c.gamma_row(r),RR,optimize=True)
    if cache:M[r]=out
    return out

def make_pattern(family,gen):
    p,r,t=family;degrees=[p,r,2,t,2,2,2]
    for attempt in range(100):
        labs=['']*7;stubs=[i for i,v in enumerate(degrees) for _ in range(v)];gen.shuffle(stubs);edges=[]
        while stubs:
            i=stubs.pop();options=[j for j,k in enumerate(stubs) if k!=i and {i,k} not in ({5,6},{1,2},{3,4})]
            if not options:break
            j=int(gen.choice(options));k=stubs.pop(j);edges.append(tuple(sorted((i,k))))
        if stubs or len(edges)*2!=sum(degrees):continue
        for j,(a,b) in enumerate(sorted(edges)):
            ch=chr(97+j);labs[a]+=ch;labs[b]+=ch
        return {'family':list(family),'blocks':labs}
    return None

def evaluate(item,RR,WW,cache=True):
    p,r,t=item['family'];b,g,h,j,k,u,v=item['blocks']
    labs=[b,'D'+g+h,'D'+j+k,'D'+u+v];mr=mixed(r,RR,cache);mt=mixed(t,RR,cache)
    ar=[B[p],mr[:,0],mt[:,1],WW]
    path,cost=plan(labs,[a.shape for a in ar],'D',max_elements=6_000_000,max_work=100_000_000)
    x.cache[(','.join(labs)+'->D',tuple(a.shape for a in ar))]=path
    first=x.metric_contract(labs,ar,e.eta,output='D')
    ar[1]=mr[:,1];ar[2]=mt[:,0]
    return first-x.metric_contract(labs,ar,e.eta,output='D')

def insert(v,basis):
    v=np.remainder(v,prime)
    for pivot,b in basis:
        if v[pivot]:v=(v-int(v[pivot])*b)%prime
    nz=np.flatnonzero(v)
    if not len(nz):return False
    pivot=int(nz[0]);v=v*pow(int(v[pivot]),-1,prime)%prime
    basis.append((pivot,v));return True

if __name__=='__main__':
    start=time.time();RR,WW=inputs();gen=np.random.default_rng(181134);basis=[];patterns=[];values=[]
    families=[(2,0,0),(2,1,1),(2,2,0),(2,2,2),(5,1,0),(5,2,1),(5,3,0),(6,0,0),(6,1,1),(6,2,0),(6,2,2)]
    for trial in range(12000):
        item=make_pattern(families[trial%len(families)],gen)
        if not item:continue
        try:val=evaluate(item,RR,WW)
        except ValueError:continue
        if insert(val,basis):
            patterns.append(item);values.append(val);print('rank',len(basis),'trial',trial,'sec',time.time()-start,flush=True)
        if len(basis)==70:break
    report={'dimension_bound':70,'rank':len(basis),'patterns':patterns,'prime':prime,
            'pivot_rows':[p for p,v in basis],'seconds':time.time()-start,'maximum_bound':x.maximum_bound}
    (root/'g04_rho2w_basis.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    np.savez_compressed(root/'g04_rho2w_basis.npz',values=values)
