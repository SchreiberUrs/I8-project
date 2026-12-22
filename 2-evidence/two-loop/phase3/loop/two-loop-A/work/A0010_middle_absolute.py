"""Signed archive 7->5 sewing of the entire low 3210 unit-Fock tester
on a regular triple root. The five-wave Cayley body and its p3 multiple
carry the same orientation into the outer corrections."""
from A0010_absolute import B,frame,T,raw_test_seeds,F,prod,controls
from A0010_fourfive import stripped
from A0010_wallshift import pols
from itertools import combinations
from functools import cache
import numpy as np,json
def diagnostic(A,fi,sc):
    left,right=frame(A,fi,sc);ll,la,ta=left;rr,lb,tb=right
    l=[None]*7;t=l.copy()
    for k,a,b in [*zip(ll[:-1],la,ta),*zip(rr[1:],lb[1:],tb[1:])]:l[k]=a;t[k]=b
    L=T.four(l,t);LR=T.four(lb,tb);J=T.little(7)
    ix=[2*i+j for i in ll[:-1]+rr[1:] for j in (0,1)]
    r=T.c4.residual_vector(lb,tb)
    w=next(v for v in T.c4.dual(lb,tb) if T.c4.dot(r,v));w=T.m.scale(w,1/T.c4.dot(r,w))
    R=np.zeros((2,10),dtype=object);R[0,::2]=r;R[1,1::2]=w
    I=np.eye(14,dtype=int).astype(object);g=np.eye(2,dtype=object)
    @cache
    def slot(word):
        ids=[0,2,5]+[6+k for k in range(8) if word>>k&1]
        rows=I[ids];vf,res=B.drop(rows,rows@J@L.T,4)
        if not vf:return 0,[]
        h,U=T.fuseslot([s[ix] for s in res],L[:,ix],LR,R,g)
        return vf*h,U
    pi=prod(T.m.s(la,ta,i,j) for i,j in combinations(range(3),2))
    @cache
    def term(words):
        hs,us=zip(*(slot(w) for w in words))
        if not all(hs):return 0
        _,r4,d5=T.fivebody(lb,tb,us)
        return -F(4)**(len(us[0])-1)*prod(hs)*(d5+pi*r4)
    total=sum(c*term(tuple(word)) for word,c in raw_test_seeds(False))
    b,m=stripped(left,right)
    p3=sum(T.m.s(lb,tb,i,j)**3 for i,j in combinations(range(5),2))/3
    expected=b*(p3+pi)
    assert total and expected
    return total/expected
def main():
    controls();records=[]
    for A,fi,sc in [((0,3,4),0,(2,3,4,7)),((2,3,4),1,(3,2,-2,5)),((1,3,6),0,(-2,4,5,7))]:
        v=diagnostic(A,fi,sc);assert v==-1,(A,fi,str(v));records.append([A,fi,str(v)])
    return dict(signed_incidence=-1,physical_3210_roots=records)
if __name__=='__main__':print(json.dumps(main(),indent=2))

