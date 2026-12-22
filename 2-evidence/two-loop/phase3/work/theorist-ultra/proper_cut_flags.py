"""Separate colliding affine cuts using only compatible poles of the physical tree factors."""
from collections import Counter
from hashlib import sha256
from itertools import combinations,product
import json
from pathlib import Path
from random import Random
import sys
import numpy as np

from proper_cut_coverage import ROOT,Site,rref,skeletons

def pole_sets(w,labels,cut,M,piv):
    v=[w.k[i] for i in labels]+cut
    entries=[]
    for size in range(2,len(v)-1):
        # Choose the side missing fixed root 0. Such splits are compatible iff nested or disjoint.
        for inds in combinations(range(1,len(v)),size):
            form=w.form(sum(v[i] for i in inds))
            if not any(form[:-1]):
                if form[-1]==0:
                    raise ValueError('forced tree pole')
                continue
            q=np.array(form)
            if not any((q-q[piv]@M)%w.p):
                entries.append((sum(1<<i for i in inds),form))
    choices=[((),())]
    for group,form in entries:
        choices.extend((taken+(group,),forms+(form,)) for taken,forms in list(choices)
                       if all((group & old) in (0,group,old) for old in taken))
    return {tuple(sorted(f)) for _,f in choices}

def coordinates(w,forms,piv):
    A=np.column_stack((np.array(forms)[:,piv],np.eye(len(forms),dtype=np.int64)))
    M,cols=rref(A,w.p)
    assert cols==list(range(len(forms)))
    return M[:,len(forms):]

def rank(M,p):
    return len(rref(M,p)[1]) if len(M) else 0

def isolate(w,spec):
    G=w.setup(spec)
    allforms=[w.form(q) for path in G[-1] for q in path]
    forms=list(dict.fromkeys(allforms))
    full=Counter(allforms)
    M,piv=rref(forms,w.p)
    assert len(forms)==len(piv) and len(forms[0])-1 not in piv
    change=coordinates(w,forms,piv)
    attempts=[]
    for kind,parts,cut in w.cuts(G):
        C=[w.form(q) for q in cut]
        if any(full[q]!=1 for q in C):
            continue
        want=tuple(sorted((full-Counter(C)).elements()))
        try:
            sets=[pole_sets(w,l,q,M,piv) for l,q in parts]
        except ValueError:
            continue
        possible={tuple(sorted(x for s in blocks for x in s)) for blocks in product(*sets)
                  if sum(map(len,blocks))==len(want)}
        assert want in possible
        if len(possible)==1:
            return kind,dict(candidates=1,rank=1,components=[l for l,q in parts])
        items=[want]+sorted(possible-{want})
        all_hyp=list(set(x for item in items for x in item))
        coeff=np.array(all_hyp)[:,piv]@change%w.p
        indices=[[all_hyp.index(x) for x in row] for row in items]
        rr=Random(178+len(possible))
        values=[]
        for _ in range(4*len(items)+12):
            point=np.array([0 if d in C else rr.randrange(1,w.p) for d in forms])
            d=coeff@point%w.p
            if np.any(d==0):
                continue
            z=[pow(int(x),-1,w.p) for x in d]
            values.append([product_mod([z[j] for j in ids],w.p) for ids in indices])
            if len(values)>=len(items)+4:
                break
        values=np.array(values,dtype=np.int64)
        rk=rank(values,w.p);sub=rank(values[:,1:],w.p)
        # Full column rank proves independence over characteristic zero from this specialization.
        if rk==len(items):
            return kind,dict(candidates=len(items),rank=rk,components=[l for l,q in parts])
        attempts.append((kind,len(items),rk,sub))
    return 'open',attempts

def product_mod(vals,p):
    x=1
    for v in vals:
        x=x*v%p
    return x

def main():
    n=int(sys.argv[1]) if len(sys.argv)>1 else 5
    p=int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isdigit() else 65537
    w=Site(n,p)
    out=[]
    for i,spec in enumerate(skeletons(n)):
        if i%100==0 and (ROOT/'STOP').exists():
            raise SystemExit('STOP')
        k,err=w.check(spec)
        if k=='overlap':
            k,details=isolate(w,spec)
            out.append(dict(skeleton=spec,kind=k,details=details))
    print(n,Counter(x['kind'] for x in out),out[:8])
    if '--save' in sys.argv:
        rec=dict(inputs={x:sha256((ROOT/x).read_bytes()).hexdigest() for x in ('proper_cut_flags.py','proper_cut_coverage.py')},
                 prime=p,n=n,collisions=out)
        (ROOT/f'proper-flags-{n}-{p}.json').write_text(json.dumps(rec,indent=2)+'\n')

if __name__=='__main__':
    main()

