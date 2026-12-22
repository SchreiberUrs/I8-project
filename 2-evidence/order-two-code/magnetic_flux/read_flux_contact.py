"""Read the flat quartic density, its cubic flux current or its constant-frame variation."""
from constant_frame_flux import *
import json
import sys

def form(entries,degree):
    result=defaultdict(Q)
    for *I,c in entries:
        if I!=sorted(set(I)) or len(I)!=degree or any(a not in range(11) for a in I):
            raise ValueError('increasing coordinate form indices expected')
        result[sum(1<<i for i in I)]+=Q(c)
    return {m:x for m,x in result.items() if x}

def euler_C(k,H):
    # E_C = -d H as an eight-form. Return its coordinate density dual.
    K=tuple(sum(t) for t in zip(*k));d={}
    for a,v in enumerate(K):
        if not v:continue
        for m,x in H.items():
            if m&(1<<a):continue
            n=m|(1<<a)
            d[n]=d.get(n,Q())+sign(1<<a,m)*x*v
    return {2047^n:-sign(2047^n,n)*x for n,x in d.items() if x}

def rows(d):
    return [[*axes(m),str(v)] for m,v in sorted(d.items())]

def evaluate(data):
    k=[];F=[]
    for w in data['waves']:
        p=tuple(map(Q,w['p']))
        if len(p)!=11:raise ValueError('eleven momentum components required')
        k.append(p)
        if 'F' in w:F.append(form(w['F'],4))
        else:F.append(flux(p,form(w['C'],3)))
    r=int(data.get('order',2));lam=Q(data.get('lambda_over_t',1))
    h={(a,b):Q(c) for a,b,c in data.get('frame_variation',())}
    if len(k)==4:
        return dict(density=str(density_variation(k,F,h,r,lam) if h else vertex(k,F,r,lam)))
    if len(k)!=3:raise ValueError('three background waves or four density slots')
    take=data.get('four_form_test_indices')
    indices=None if take is None else [sum(1<<a for a in I) for I in take]
    H=h7_variation(k,F,h,r,lam,indices) if h else h7(k,F,r,lam,indices)
    out={'H7':rows(H)}
    if take is None:out['E_C']=rows(euler_C(k,H))
    return out

if __name__=='__main__':
    with open(sys.argv[1],encoding='utf-8') as f:
        print(json.dumps(evaluate(json.load(f)),indent=2))
