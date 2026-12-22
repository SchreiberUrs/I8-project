"""Origin-order certificate for the remaining all-soft and three-hard GX walls on B0."""
from A0011_velocity_source import rays,central
from B6_triple_wall import R,Poly,det,structure,subbound,superfactor,INF
from B6_wall_symbol import words
from itertools import combinations
def pure(A,j,weights):
    group=A if min(A)>=3 else tuple(range(3,7));assert j in group
    tau=R(Poly([0,1]));rs=rays();xi=central.XI
    def frames(z):
        ss=[z if j==k else weights[k-3]*tau for k in range(3,7)]
        ell=[tuple(map(R,(v,1))) for v in xi];h=((1,0),(0,1),(-1,-1))
        hardr=[[R(q)-sum(a*v[k] for a,v in zip(ss,rs))/3 for k,q in enumerate(row)] for row in h]
        hardl=[[R(1),R(0)] for _ in h]
        for k in (0,1):
            X,Y=[sum(a*(int(k==0)-l[k])*v[m] for a,v,l in zip(ss,rs,ell)) for m in (0,1)]
            for row,c in zip(hardl,((2*X-Y)/3,(2*Y-X)/3,-(X+Y)/3)):row[k]+=c
        return hardl+ell,hardr+[[a*q for q in v] for a,v in zip(ss,rs)]
    def mat(l,t,labels):return [[sum(l[k][a]*t[k][b] for k in labels) for b in range(2)] for a in range(2)]
    m=det(*mat(*frames(R(0)),group));slope=det(*mat(*frames(R(1)),group))-m
    if not m or not slope:return
    z=-m/slope
    assert z.val()==slope.val()==1
    l,t=frames(z);q=mat(l,t,A);assert not det(*q)
    _,a,b=min((q[a][b].val(),a,b) for a in range(2) for b in range(2))
    l+=[[q[k][b]/q[a][b] for k in range(2)]];t+=[q[a]]
    L,D,cost=structure(A)
    U=[[det(t[i],t[k]).val() for k in range(8)] for i in range(8)]
    assert all(det(l[i],l[k]).val()>=L[i][k] and U[i][k]>=D[i][k] for i,k in combinations(range(8),2))
    val=subbound(A,L,D,U)
    return int(min((val+superfactor(A,D,p)-cost for p in words(0,j-2)),default=INF))
def main():
    out=[]
    for A in [(0,1,2),*combinations(range(3,7),3)]:
        for j in range(4,7):
            if min(A)>=3 and j not in A:continue
            for weights in [(2,3,5,7),(3,-1,4,6),(3,4,2,-3)]:
                v=pure(A,j,weights)
                if v is not None and v>4:break
            assert v is not None and v>4,(A,j,v)
            out.append(dict(quartic=A,marked=j,radial_lower_bound=v,fixture=weights))
    return out
if __name__=='__main__':print(__import__('json').dumps(main(),indent=1))

