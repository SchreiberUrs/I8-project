"""Audit one ten-partition exceptional return on separated rational charts.

At epsilon=p and 2p the ordinary evaluator uses four toric variables.
Writing V(e)=c[-1]/e+c[0]+..., the combinations p V(p) and
2 V(2p)-V(p) give respectively c[-1] and c[0] modulo p. The five-variable
calculation computes the same quantities by different coefficient operations.
"""
from A0010_Qinner import pick,init,controls,FLAGS
from A0010_collision import BASE,DELTA
from A0010_collision_inner import geometry,prepared
import json
P=65537
def reduce(x):
    assert int(x.q)%P
    return int(x.p)*pow(int(x.q),-1,P)%P
def contact_check():
    from fractions import Fraction as Rat
    import A0010_Qcompact as M
    import A0010_collision as C
    j,th,i=3,0,6;d=(2,3,-1,4);ordinary=[]
    for e in (P,2*P):
        f=list(BASE);f[-1]=tuple(a+e*b for a,b in zip(BASE[-1],DELTA))
        FLAGS.append(tuple(f))
        try:ordinary.append(list(map(Rat,M.one(j,i,th,len(FLAGS)-1,d)[0])))
        finally:FLAGS.pop()
    L,B,r,p,s,ex=C.geometry(j,i,th,d);assert ex
    finite=C.state(j,i,L,B,r,p,s,C.R.D)[0]
    principal=C.state(j,i,L,B,r,p,s,(*C.R.D[:-1],0))[0]
    def red(f):
        f=Rat(f);return f.numerator*pow(f.denominator,-1,P)%P
    for x,y,v,w in zip(*ordinary,finite,principal):
        assert red(P*x)==red(w) and red(2*y-x)==red(v)
    assert sum(bool(Rat(x)) for x in principal)==7
    return dict(root=[j,th,i],exact_regular=finite,exact_principal=principal,columns=9)
def main():
    init();controls();j,th,i=3,1,6;d=(2,3,-1,4);outs=[]
    for e in (P,2*P):
        f=list(BASE)
        f[-1]=tuple(a+e*b for a,b in zip(BASE[-1],DELTA))
        FLAGS.append(tuple(f))
        try:outs.append(pick(j,i,th,len(FLAGS)-1,d)[0])
        finally:FLAGS.pop()
    L,B,r,p,s,ex=geometry(j,i,th,d);assert ex
    finite=prepared(L,B,r,p,s,j,i,(1,))[0]
    residue=prepared(L,B,r,p,s,j,i,(0,))[0]
    for x,y,v,w in zip(*outs,finite,residue):
        assert reduce(P*x)==reduce(w) and reduce(2*y-x)==reduce(v)
    assert any(finite)
    return dict(root=[j,th,i],prime=P,ordinary_epsilon=[P,2*P],checked_partitions=len(finite),
                finite=list(map(str,finite)),residue=list(map(str,residue)),regular_contact=contact_check())
if __name__=='__main__':print(json.dumps(main(),indent=2))
