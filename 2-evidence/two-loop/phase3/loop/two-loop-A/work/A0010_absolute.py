"""Absolute 3330 wall incidence in the archived 7->5 physical sewing.
Compare its signed residue directly against the low pure-gravity numerator
on every exceptional wall over Q, including both D5 and stu*R5."""
from A0010_fourfive import frame,raw_test_seeds,tuplepol,T,F,prod,controls
from A0010_topwall import run as magnitude
from A0010_flags import W,FLAGS
import sys,json
sys.path.append(str(W.parents[1]/'two-loop-B/work'))
import B6_gx_absolute as B
def evaluate(side,fi,sc):
    left,right=frame(side,fi,sc);ll,ls,ts=left;rr,lr,tr=right
    l=[None]*7;t=l.copy()
    for i,v,w in [*zip(ll[:-1],ls,ts),*zip(rr[1:],lr[1:],tr[1:])]:
        l[i]=v;t[i]=w
    archived=B.frame
    B.frame=lambda A:(l,t,lr[0],tr[0],rr[1:])
    try:
        raw=sum(c*B.component(side,ws)[0] for ws,c in raw_test_seeds(True))
    finally:B.frame=archived
    occ=[0,0,1,0,1,1,1];a=[occ[i] for i in ll[:-1]];q=2-sum(a);g=[1-q]+[occ[i] for i in rr[1:]]
    pi=prod(T.m.s(ls,ts,i,j) for i,j in ((0,1),(0,2),(1,2)))
    factor=(tuplepol(left,a+[q],1)*tuplepol(right,g,1))**8*T.m.f4(ts,ls,1)
    pure=factor*(T.m.f5(tr,lr,2)+pi*T.m.f5(tr,lr,1))
    if not pure:return None
    assert raw and raw/pure==-1,(side,raw/pure)
    return str(raw/pure)
def main():
    controls();rec=[]
    for fi in (0,1):
        for h in range(3):
            for j in (4,5,6):
                controls();A=(h,3,j)
                for sc in ((2,3,4,7),(-2,4,5,7),(3,2,-2,5),(3,5,4,1)):
                    try:v=evaluate(A,fi,sc)
                    except (ZeroDivisionError,StopIteration):continue
                    if v:break
                else:raise AssertionError(('no regular cut',A,fi))
                rec.append((fi,A,sc,v))
    walls=json.loads((W/'A0010-topwall.json').read_bytes())
    assert all(F(z['normalized_stripped'])==36 for z in walls)
    return dict(exact_absolute_incidence=-1,fixtures=rec,marked_high_over_low='-1',oriented_normalized_wall='-36')
if __name__=='__main__':print(json.dumps(main(),indent=2))

