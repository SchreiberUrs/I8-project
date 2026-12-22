from A0012_charged_lift import *
from functools import cache
from A0012_nine_plane import dot
def canonical(h,state):
    n=slot_n(h,h,h);pv=sparse(h);ns={j+5:a for j,a in enumerate(n) if a}
    if state[0]:
        q=rs_gauge(h,n,state[1]);return (1,q)
    H,C=state[1];H={k:a for k,a in H.items() if k[0]<=k[1]}
    t=sympair(ns,H);xi=combine((1,t),(-sdot(ns,t)/2,pv))
    H=combine((1,H),(-2,sym(pv,xi)))
    H={r:a for (i,j),a in H.items() for r in {(i,j),(j,i)}}
    C=combine((1,C),(-1,G['formwed_vec'](pv,interior(ns,C))))
    return (0,(H,C))
def fields(v):
    if v[0]:return {(1,i,m):a for (i,m),a in v[1].items()}
    H,C=v[1];return {(0,i,j):w for (i,j),w in H.items() if i<=j}|{(2,k):w for k,w in C.items()}
def record(h,ori,axis):
    ops,top=states(h,ori,axis)
    expected=[]
    for i in (8,9):
        e=unit(5,axis)
        v=odd(h[i],add(e,scale(-Q(dot(e,h[i]),h[i][4]),unit(5,4)))) if i==8+ori else form(h[i],e)
        expected.append(fields(canonical(h[i],v)))
    @cache
    def cut(i,mask):
        if not mask:return top[i]
        j=mask.bit_length()-1;prev=cut(i,mask^(1<<j))
        if not fields(prev):return (1-prev[0],{} if not prev[0] else ({},{}))
        ep={31:1} if j==0 else G['eps_contract'](j-1)
        return canonical(h[i],G['charge'](sparse(h[i]),ep,prev))
    out={};live=0
    for l in range(64):
        sign=1;left=top[8][0]
        for j in range(6):
            if l>>j&1:left^=1
            elif left:sign=-sign
        a,b=fields(cut(8,l)),fields(cut(9,63^l))
        if a and b:live+=1
        for i,u in a.items():
            for j,v in b.items():acc(out,(i,j),sign*u*v)
    orig={(i,j):u*v for i,u in expected[0].items() for j,v in expected[1].items()}
    key=next(iter(orig));fac=Q(out[key],orig[key])
    assert out=={k:fac*v for k,v in orig.items()} and fac
    return [str(fac),ops['determinant'],str(Q(fac, Q(ops['determinant']))),live]
def main():
    h,v,_=hdata();out={}
    for x in (0,1):
        H=[add(a,scale(x,b)) for a,b in zip(h,v)]
        out[x]=[record(H,ori,axis) for ori in range(2) for axis in range(4)]
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

