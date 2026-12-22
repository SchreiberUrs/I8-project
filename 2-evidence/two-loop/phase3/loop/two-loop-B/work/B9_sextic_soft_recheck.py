"""Rebuild the soft matrix by differentiating labelled densities and using literal exterior supercharges."""
from collections import Counter
from itertools import permutations
from functools import cache
from math import prod
from fractions import Fraction as Q
from pathlib import Path
import json,hashlib
from B9_quintic_gram import W,kin,pairs
import B9_quintic_recheck as ward
from B9_quintic_all import vec_pats,vector_wave
from flint import fmpq_mat

flip = str.maketrans('+-','-+')
ward.TEST = {15:1,51:1,102:1,240:1}
typ_pat = cache(ward.patterns)
@cache
def frame(seed):
    a,b=kin(seed)
    return ward.coefficients(a,b), a[0]**4*b[pairs.index((2,3))]**4, [u*v for u,v in zip(a,b)]
@cache
def stripped(seed,word,mask):
    tab,den,_=frame(seed)
    return Q(sum(v*prod(tab[o,19 if (mask>>f)&1 else 3] for f,o in enumerate(oc))
                 for oc,v in typ_pat(word)[mask]),den)
def orbit(spec, ij, mark):
    terms = Counter()
    for w in (spec,spec.translate(flip)):
        for h in range(len(w)):
            if w[h] != mark or any(h in e for e in ij):
                continue
            rem = [i for i in range(6) if i!=h]
            for p in permutations(rem):
                t = ''.join(w[j] for j in p)
                ep = tuple(sorted(pairs.index(tuple(sorted((p.index(i),p.index(j))))) for i,j in ij))
                terms[t,ep] += 1
    return terms
def mat_element(recipe,seed,mask):
    w,ij=recipe
    mark = '-' if mask==15 else '+' if mask==240 else 's'
    ms=frame(seed)[2]
    return sum(k*stripped(seed,w,mask)*prod(ms[j] for j in ee) for (w,ee),k in orbit(w,ij,mark).items())
def vector_extreme(seed):
    a,b=kin(seed)
    ms=frame(seed)[2]
    spin=vector_wave()
    orb=orbit('vv+-ss',[(0,2)],'s')
    tot=0
    for (w,(e,)),mult in orb.items():
        if not hasattr(vector_extreme,'tab'):
            vector_extreme.tab={}
        pat=vector_extreme.tab.setdefault(w,None)
        if pat is None:
            pat=vec_pats(w,spin)
            vector_extreme.tab[w]=pat
        vec=tuple(i for i,t in enumerate(w) if t=='v')
        tot+=mult*ms[e]*b[pairs.index(vec)]**2*sum(v*prod(b[h] for h in patn) for patn,v in pat.items())
    return tot
def main():
    inp=W/'B9-sextic-soft.json'
    s=json.loads(inp.read_bytes())
    mat=[[mat_element(r,seed,m) for seed,m in s['probes']] for r in s['recipes']]
    assert [[str(v) for v in row] for row in mat]==s['matrix']
    A=fmpq_mat([[str(v) for v in row] for row in mat]);assert str(A.det())==s['det']
    x=vector_extreme(2340)
    assert x and x==2*s['vector_neutral_soft_extreme']
    out=W/'B9-sextic-soft-recheck.json'
    out.write_text(json.dumps(dict(rank=A.rank(),det=str(A.det()),vector_normalizer_sum=x,
        combined_minor_mod1009=int(x*A.det())%1009,vector_seed=2340,
        inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),inp,
             W/'B9_quintic_recheck.py',W/'B9_quintic_all.py')}),separators=(',',':'))+'\n',encoding='utf-8')
    print(A.rank(),int(A.det())%1009,x,int(x*A.det())%1009,hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
