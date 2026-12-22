"""Labelled four- and five-gravitino first-normal currents in the common bottom frame."""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from hashlib import sha256
import bottom_current as c

HERE=Path(__file__).resolve().parent


def run():
    pin="8653a40b32f24e68c2eea8b190be04a93f592ecf4a844e6fb02935eee5baef12"
    assert sha256((HERE/"bottom_current.py").read_bytes()).hexdigest()==pin
    table=c.sym.load()
    C=("C",(1,2,3)); D=("C",(2,3,4)); S=("S",4,(1,2,3,4))
    tests=[]
    for a in ((1,2,0,0,0),(1,2,0,0,1),(1,2,0,0,2)):
        tests.append((tuple((i!=2,v) for i,v in enumerate(a)),D,C))
    for a in ((1,2,3,4,0),(1,2,0,0,1),(1,0,0,0,0)):
        tests.append((tuple((True,v) for v in a),S,C))
    entries=[[Q(0)]*120 for _ in tests]
    for w,points in c.integ.rule(3):
        for point in points:
            x,pf=c.chart(table,point)
            for i,o in enumerate(c.orders):
                for j,ts in enumerate(tests):
                    entries[j][i]+=w*c.read(x,pf,o,*ts)
    assert [sum(z) for z in entries]==[0,0,0,-Q(1,5040),0,0]
    assert [z[0] for z in entries]==[-Q(1,483840),Q(1,51840),Q(137,3628800),
                                    -Q(1,1013760),-Q(1,591360),Q(1,665280)]
    for z in entries:
        print("ordered",z[0],"labelled",sum(z),"nonzero orderings",sum(bool(a) for a in z),flush=True)


if __name__=="__main__": run()
