"""Independent proper-cut verification of the weighted five-graviton integrand representative."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

from pentabox_tree_pair import *

def run():
    out=[]
    for p in (1009,65537):
        for j,(seed,S) in enumerate(((51,(0,1)),(63,(1,3)),(69,(2,4)))):
            w=Generic(p,seed)
            plus_cases=((0,1),(0,2),(3,4),(0,1,4),())
            for trial in range(20):
                cut=compact_cut(w,S)
                ref=w.reference([[q] for q in cut])
                try:
                    control=routed(w,S,cut,plus_cases[0])
                    e={i:w.u if i in plus_cases[0] else w.v for i in range(5)}
                    a=physical(w,S,cut,e,ref)
                except ValueError:
                    continue
                break
            else:
                raise ArithmeticError('no nonsingular test site')
            for i,plus in enumerate(plus_cases):
                e={j:w.u if j in plus else w.v for j in range(5)}
                phys,A,B=physical(w,S,cut,e,ref) if i else a
                val,count,part=routed(w,S,cut,plus) if i else control
                assert phys==2**14*val%p,(p,seed,S,plus,phys,val)
                if i==0:
                    new=w.reference([[q] for q in cut])
                    phys2,A2,B2=physical(w,S,cut,e,new)
                    assert np.array_equal(A,A2) and np.array_equal(B,B2)
                    e[S[0]]=w.k[S[0]]
                    z,G,H=physical(w,S,cut,e,ref)
                    assert not np.any(G) and not np.any(H)
                out.append(dict(prime=p,seed=seed,attempt=trial,subset=S,plus=plus,physical=phys,
                                candidate=val,topologies=part,counts=count))
    return out

if __name__=='__main__':
    tests=run()
    print('ordinary tree-pair checks',len(tests),'nonzero',sum(t['physical']!=0 for t in tests))
    if '--save' in sys.argv:
        root=Path(__file__).resolve().parent
        inputs={name:sha256((root/name).read_bytes()).hexdigest() for name in
                ('pentabox_tree_pair.py','pentabox_pair_suite.py','pentabox_tendim.py','pentabox-forest.json')}
        (root/'pentabox-pair-suite.json').write_text(json.dumps(dict(inputs=inputs,tests=tests),separators=(',',':'))+'\n')

