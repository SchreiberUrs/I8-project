"""Bose dimensions in the extra exterior-two right detector sector."""
from pathlib import Path
import sys,json
ARCH=Path(str(__import__('pathlib').Path(__file__).resolve().parents[4]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'))
sys.path.insert(0,str(ARCH))
import seven_corner_complex_dimensions as C
from functools import cache
from math import factorial
import numpy as np
F,B=C.F,C.B
def main():
    F.N=28;F.parts=[t for n in range(0,29,2) for t in B.types(n)]
    F.index={t:i for i,t in enumerate(F.parts)};F.degrees=np.array(list(map(sum,F.parts)))
    F.leg.cache_clear();F.cycle.cache_clear();F.blocks=F.make_splits()
    cs=list(B.types(7));vals=np.array([F.cycle(c) for c in cs],dtype=object)
    @cache
    def dim(lam,std=False):
        n=sum(lam);ix=np.flatnonzero(F.degrees==n);den=factorial(n)
        ch=np.array([B.sym_char(lam,F.parts[i])*(den//B.z(F.parts[i])) for i in ix],dtype=object)
        nums=vals[:,ix]@ch;assert all(z%den==0 for z in nums)
        ans=sum((z//den)*(5040//B.z(c))*((c.count(1)-1) if std else 1) for z,c in zip(nums,cs))
        assert ans%5040==0
        return int(ans//5040)
    def sizes(tail,symmetric):
        def shape(mu):return C.strip(tuple(5+(mu[i] if i<len(mu) else 0) for i in range(4))+tail)
        terminal=(2,2,1,1) if symmetric else (2,2,2,0)
        return dict(mid=[dim(shape(l),True) for l in [(2,1,1),(1,1,1,1)]],
                    last=dim(shape(terminal)),relation=sum(dim(v) for v in C.vector(shape((1,1,1)))))
    control=sizes((2,0,0),True)
    assert control==dict(mid=[1490,145],last=207,relation=663)
    return sizes((1,1,0),False)
if __name__=='__main__':print(main(),flush=True)
