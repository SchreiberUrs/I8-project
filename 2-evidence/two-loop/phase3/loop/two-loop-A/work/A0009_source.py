"""Replay the initialized septimal source on both actual cut types.
Call read-only archived evaluation functions and never their output writers.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import prod,comb
import json,sys,random
from A0006_benchmark import controls
import numpy as np

def main():
    controls()
    archive=Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
    sys.path.insert(0,str(archive))
    from contextlib import redirect_stdout
    from io import StringIO
    with redirect_stdout(StringIO()):
        import seven_six_dimensional_pair_map as M
        import seven_actual_order3_triple as T
    a=json.loads((archive/'seven-actual-order3-pair-428.json').read_bytes())
    b=json.loads((archive/'seven-actual-order3-triple.json').read_bytes())
    data={int(k):Q(v) for k,v in a['sextic'].items()}
    assert len(data)==1810 and all(data.values())
    assert a['modulus']==prod(a['primes'])>2*a['height_bound']
    G=M.S.frame(a['frame']);l,t,g,h,kap=M.split(G,np.array(list(map(Q,(2,-3,5,7)))),Q(1),Q(1))
    pair=[];rng=random.Random(731)
    for n in range(1,6):
        controls();rows=[M.tests(B,rng,n) for B in (l,l,t,t)]
        value=M.read([data],rows,[g,g,h,h],G,kap)[0]
        assert isinstance(value,Q) and value and value==Q(a['septimal_pair_reads'][n-1])
        for j,B in enumerate((l,l,t,t)):
            for k in range(n):rows[j][k]+=B[k%4]*Q(k+1,5)
        assert M.read([data],rows,[g,g,h,h],G,kap)[0]==value
        pair.append(str(value))
    F=T.T.fixture();rng=random.Random(883)
    frames=[np.eye(2,dtype=int).astype(object)]*4
    changed=[np.array([[2,1],[1,1]],dtype=object)]*2+[np.array([[1,-2],[1,-1]],dtype=object)]*2
    triple=[]
    for j,n in enumerate((2,3,4)):
        controls();rows=[M.tests(B,rng,n) for B in (F[0],F[0],F[1],F[1])]
        value=T.read(rows,F,frames)
        assert isinstance(value,Q) and value and value==Q(b['reads'][j])==T.read(rows,F,changed)
        for k,B in enumerate((F[0],F[0],F[1],F[1])):
            for i in range(n):rows[k][i]+=B[i]*Q(4,3)
        assert T.read(rows,F,frames)==value
        triple.append(str(value))
    return dict(initialization=a['unit'],sextic_terms=len(data),pair_count=comb(7,2),triple_count=comb(7,3),
                pair_reads=pair,triple_reads=triple,nonzero_double_incidence=[comb(7,2)*comb(5,3),comb(7,3)*comb(4,3)//2])
if __name__=='__main__':print(json.dumps(main(),indent=2))
