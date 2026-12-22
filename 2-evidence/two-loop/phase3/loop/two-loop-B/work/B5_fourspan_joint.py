"""Joint GL3 extremal reads of the same global Sp6 label polynomials."""
from itertools import product
import json,random,sys
import numpy as np
import B5_fourspan_sections as F
def retarget(nu,cand,eps):
    nodes,num,es=cand
    counts=[tuple(2+sum(s==e for h,s in zip(nu,eps) if h>j) for e in (1,-1)) for j in range(nu[0])]
    nodes=[[*(counts[i] if i<len(counts) else b[:2]),b[2],b[3]] for i,b in enumerate(nodes)]
    if any(min(l,r)<len(c) for l,r,c,_ in nodes):return None
    return nodes,num,es
def run(nu,signs,lim,verify=False):
    size=next(x['dimension'] for x in json.loads((F.ARCH/'seven-gram-leading-exact.json').read_bytes())['labels'] if tuple(x['shape'])==nu)
    eps=[tuple(1 if s=='p' else -1 for s in spec) for spec in signs]
    sizes=[]
    for e in eps:
        mu=tuple(4+x for x in sorted((i*j for i,j in zip(nu,e)),reverse=True));a=(sum(mu)-4)//4
        sizes.append(min(size,F.balanced(7,a+4,(12,12,*(a+x for x in mu)),a%2))+2)
    prime=F.P;table=F.fixture(max(sizes));piv={}
    def row(c):
        vs=[]
        for e,n in zip(eps,sizes):
            tensor=retarget(nu,c,e);v=None
            if tensor:
                z=F.terms(tensor)
                if len(z)>24:return None
                v=F.evaluate(z,tensor[2],table)
            vs.append(np.zeros(n,dtype=np.int64) if v is None else v[:n])
        return np.concatenate(vs)
    def add(v):
        for k,w in piv.items():
            if v[k]:v=(v-v[k]*w)%prime
        nz=np.flatnonzero(v)
        if not len(nz):return None
        k=int(nz[0]);d=int(v[k]);piv[k]=v*pow(d,-1,prime)%prime;return [k,d]
    name='B5-4D-joint-'+''.join(map(str,nu))
    dest=F.root/(name+'.json')
    rec=json.loads(dest.read_bytes()) if dest.exists() else dict(nu=nu,eps=eps,cap=size,columns=[],phase=0,tried=0)
    assert rec['eps']==[list(e) for e in eps] or rec['eps']==eps
    for v in rec['columns']:assert add(row(v['tensor']))==v['pivot']
    if verify:return len(piv)
    known=[]
    for s in signs:
        p=F.root/('B5-4D-'+''.join(map(str,nu))+'-'+s+'.json')
        if p.exists():known.extend(c['tensor'] for c in json.loads(p.read_bytes())['columns'])
    if not rec['phase']:
        for c in known:
            v=row(c)
            if v is not None and (a:=add(v)):rec['columns'].append(dict(tensor=c,pivot=a))
        rec['phase']=1;dest.write_text(json.dumps(rec,separators=(',',':')))
    rng=random.Random(63394)
    print(name,'starting',len(piv),'cap',size,flush=True)
    for i in range(lim):
        c=F.candidate(nu,eps[i%len(eps)],rng)
        if i<rec['tried']:continue
        if c and (v:=row(c)) is not None and (a:=add(v)):rec['columns'].append(dict(tensor=c,pivot=a))
        if i%150==0 or len(piv)==size or i+1==lim:
            rec['tried']=i+1;dest.write_text(json.dumps(rec,separators=(',',':')))
            print(name,i,len(piv),flush=True)
        if len(piv)==size:break
    return len(piv)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        n,ss,lim=arg.split(':');run(tuple(map(int,n)),ss.split(','),int(lim))
