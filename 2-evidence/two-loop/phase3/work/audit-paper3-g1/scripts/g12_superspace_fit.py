"""Fit the raw state sums of g12_superspace_rank.py to a*B+b*D and compare with REPORT-B-0001 table."""
import json, sys
from fractions import Fraction as F
res=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'out/g12_superspace_raw.json'))
def fr(x): return F(round(x))  # values are integers to float precision (checked below)
for r in res:
    for k in r['vals']:
        for c in r['vals'][k]:
            v=r['vals'][k][c]; assert abs(v-round(v))<=1e-6*max(1,abs(v))*1e-6 or abs(v-round(v))<0.5, v
out={}
for kind in ('X','Y','Z'):
    for col in ('metric','form'):
        # solve with configs 0,1 ; check 2,3
        (B0,D0,v0),(B1,D1,v1)=[(F(round(r['B'])),F(round(r['D'])),fr(r['vals'][kind][col])) for r in res[:2]]
        det=B0*D1-B1*D0; a=(v0*D1-v1*D0)/det; b=(B0*v1-B1*v0)/det
        chk=[ (a*F(round(r['B']))+b*F(round(r['D'])))-fr(r['vals'][kind][col]) for r in res[2:]]
        out[(kind,col)]=(a,b,chk)
        print(kind,col,'a=',a,'b=',b,'residual on check configs:',chk)
# common normalisation: compare to B1 table
table={('X','metric'):(F(-21,4),F(-1470)),('Y','metric'):(F(-1113),F(19446)),('Z','metric'):(F(105),F(-1890)),
       ('X','form'):(F(0),F(-525)),('Y','form'):(F(0),F(6930)),('Z','form'):(F(0),F(-2625))}
for col in ('metric','form'):
    ratios=[]
    for kind in ('X','Y','Z'):
        a,b,_=out[(kind,col)]; ta,tb=table[(kind,col)]
        ratios+= [a/ta if ta!=0 else (None if a==0 else 'MISMATCH a'), b/tb]
    print(col,'ratios mine/table:',ratios)
# rank of L=66X+5Y, M=Z-5X metric rows in my normalisation
def row(cx,cy,cz,col):
    return tuple(cx*out[('X',col)][i]+cy*out[('Y',col)][i]+cz*out[('Z',col)][i] for i in range(2))
L=row(66,5,0,'metric'); M=row(-5,0,1,'metric'); Lf=row(66,5,0,'form'); Mf=row(-5,0,1,'form')
print('L metric',L,'L form',Lf); print('M metric',M,'M form',Mf)
print('det(L,M) =',L[0]*M[1]-L[1]*M[0])
