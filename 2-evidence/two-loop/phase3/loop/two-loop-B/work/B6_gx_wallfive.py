"""Leading five-wave anti-MHV body on the exceptional GX one-hard triple walls."""
from A0010_sew import M,F
from itertools import combinations
from fractions import Fraction
af=M.m.af
def br(x,y):return x[0]*y[1]-x[1]*y[0]
def firstmass(right,x,y):
    # Three hard vectors p0,p1,p2 and two soft c,d. At first total order
    # all soft-soft masses vanish; conservation fixes every hard-hard mass.
    p=[(1,0),(0,1),(-1,-1)];rr=p+list(right);s=[[0]*5 for _ in range(5)]
    for i in range(3):
        for j,a in [(3,x),(4,y)]:s[i][j]=s[j][i]=-a*br(p[i],rr[j])
    for i,j in combinations(range(3),2):
        k=3-i-j;s[i][j]=s[j][i]=s[k][3]+s[k][4]
    assert all(sum(q)==0 for q in s)
    return s,rr
def data(s):
    def entries(seq):
        x1,x2,x3,x4,x5=[s[i][j] for i,j in zip(seq,seq[1:]+seq[:1])]
        a,b,c,d,e=seq
        return x3*(-x1*(x1+2*x2+x3)+x3*x4+x4*x4)+x1*x5*(x1+x5),-s[a][c]*s[b][d]*(x1+x2+x3+x4+x5)
    a,b=entries((0,1,2,3,4));d,c=entries((0,2,1,3,4))
    M=[[a,b],[c,d]];S=[[s[0][1]*(s[0][2]+s[1][2]),s[0][1]*s[0][2]],[s[0][1]*s[0][2],s[0][2]*(s[0][1]+s[1][2])]]
    return M,S,sum(s[i][j]**3 for i,j in combinations(range(5),2)),a*d-b*c
def stripped(right,x,y):
    s,r=firstmass(right,x,y);M,S,p,det=data(s)
    l=[F(1,1)/(__import__('math').prod(br(r[i],r[j]) for i,j in zip(seq,seq[1:]+seq[:1]))) for seq in [(0,1,2,4,3),(0,2,1,4,3)]]
    u=[F(1,1)/(__import__('math').prod(br(r[i],r[j]) for i,j in zip(seq,seq[1:]+seq[:1]))) for seq in [(0,1,2,3,4),(0,2,1,3,4)]]
    H=sum(l[i]*S[i][j]*u[j] for i in range(2) for j in range(2))
    G=sum(l[i]*S[i][k]*M[k][j]*u[j] for i in range(2) for j in range(2) for k in range(2))
    return 2*(p*G/3+det*H)
def coeff(right):
    p=[F(0)]*9
    for i in range(9):
        v=stripped(right,i,1);q=[v]
        for j in range(9):
            if j==i:continue
            q=[(a-j*b)/(i-j) for a,b in zip([0]+q,q+[0])]
        p=[a+b for a,b in zip(p,q)]
    assert sum(v*F(11)**j for j,v in enumerate(p))==stripped(right,11,1)
    return p
if __name__=='__main__':
    for r in [((2,-3),(3,1)),((1,2),(4,-1))]:print(r,list(map(str,coeff(r))))

