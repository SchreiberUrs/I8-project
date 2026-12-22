"""Determine the physical extreme 4+5 sewing sign using a literal four-flavour 5D component."""
from A0010_sew import drop,M,F,np
from B6_central3321 import FLAGS,XI
from itertools import combinations
from math import prod
import seven_six_dimensional_triple_map as T
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def frame(A,flags=0):
    rs=FLAGS[flags];u=[F(2),F(-1),F(3),F(0)]
    def mom(z):
        u[-1]=F(z);ls=[(F(v),F(1)) for v in XI];hs=[(F(1),F(0))]*3
        for i in (0,1):
            hs[i]=tuple(hs[i][a]-sum(s*r[i]*x[a] for s,r,x in zip(u,rs,ls)) for a in range(2))
        t=[(F(1),F(0)),(F(0),F(1)),(F(-1),F(-1))]+[tuple(x*s for x in r) for r,s in zip(rs,u)]
        l=hs+ls;mat=[[sum(l[i][a]*t[i][b] for i in A) for b in (0,1)] for a in (0,1)]
        return l,t,mat
    m0=det(*mom(0)[2]);m1=det(*mom(1)[2]);z=-m0/(m1-m0)
    l,t,q=mom(z);assert det(*q)==0 and z
    h=next(b for b in (0,1) if q[0][b])
    li=(F(1),q[1][h]/q[0][h]);ti=tuple(q[0]);rest=[i for i in range(7) if i not in A]
    return l,t,li,ti,rest
def component(A,soft):
    l,t,li,ti,rest=frame(A)
    lb=[li]+[l[i] for i in rest];tb=[ti]+[t[i] for i in rest]
    la=[l[i] for i in A]+[li];ta=[t[i] for i in A]+[tuple(-x for x in ti)]
    pro=lambda a,b:np.array(T.four(a,b),dtype=object)
    B=pro(l,t);LR=pro(lb,tb);ix=[2*i+j for i in list(A)+rest for j in (0,1)]
    r=T.c4.residual_vector(lb,tb);w=next(u for u in T.c4.dual(lb,tb) if T.c4.dot(r,u));w=T.m.scale(w,1/T.c4.dot(r,w))
    R=np.zeros((2,10),dtype=object);R[0,::2]=r;R[1,1::2]=w
    g=np.eye(2,dtype=object);I=np.eye(14,dtype=int).astype(object);J=T.little(7)
    hs=[];us=[]
    for f in range(4):
        ids=[0,2,5]+[2*j+a for j in range(3,7) for a in (0,1) if (soft[f]>>(2*(j-3)+a))&1]
        rows=I[ids];vf,res=drop(rows,rows@J@B.T,4)
        if not vf:return 0,0
        h,U=T.fuseslot([s[ix] for s in res],B[:,ix],LR,R,g)
        if not h:return 0,0
        hs.append(vf*h);us.append(U)
    cl,r4,d5=T.fivebody(lb,tb,us)
    pi=prod(T.m.s(la,ta,i,j) for i,j in combinations(range(3),2))
    actual=-prod(hs)*(d5+pi*r4)
    fs=[[(1,0,3,2)[(word>>(2*j))&3] for j in range(4)] for word in soft]
    sign=sum((3+j+f)*z.bit_count() for f,vec in enumerate(fs) for j,z in enumerate(vec))
    sign+=sum((v[j]>>1)*(v[n]&1) for v in fs for j in range(4) for n in range(j+1,4))
    xs=[]
    for f,v in enumerate(fs):
        for a in (0,1):
            omit=[j for j in range(4) if not v[j]&(1<<a)];assert len(omit)==1
            k=3+omit[0];sign+=omit[0]
            def stem(i):return det(ti,t[i]) if i in A else 0
            xs.append(det(t[0],t[1])*stem(k)-det(t[0],t[k])*stem(1)+det(t[1],t[k])*stem(0))
    screen=T.m.f4(ta,la,1)*(T.m.f5(tb,lb,2)+pi*T.m.f5(tb,lb,1))*prod(xs)*(-1)**sign
    return actual,screen
def main():
    for A in [(0,3,6),(1,3,6),(2,3,6)]:
        for pos in (3,6):
            w=sum((1 if i==pos else 2)<<(2*(i-3)) for i in range(3,7))
            q,p=component(A,[w]*4)
            print(A,pos,'ratio',q/p if p else (q,p),flush=True)
if __name__=='__main__':main()

