# Arithmetic checks for Section 3 (exact rational arithmetic, standard library only).
from fractions import Fraction as F
# R218 CURVATURE (3): G^2 u^3/W with u=-K/G, K=M/(256 nu), M=2ac  -> (ac)^3/(32 nu^3)
G=F(1,512); W=F(-1,128)
ac=F(1); nu=F(1); M=2*ac; K=M/(256*nu); u=-K/G
print("G^2u^3/W =", G**2*u**3/W, " target (ac)^3/(32nu^3) =", ac**3/(32*nu**3))
# R205 RANKS arithmetic
print("r8>=",16363-16718+431," r9>=",16431-17131+1055," r10>=",10891-11634+1442," r11>=",4756-5198+1185," r12>=",1330-1467+579)
print("dim H1 =",1055-355-699, " r8+r9 =",76+355," r10+r11 =",699+743)
# R219 GLOBAL (4): C+ = U - K + S
for U,Kd,S,C in [(7,0,0,7),(83,1,0,82),(431,3,2,430),(1055,4,2,1053)]: assert U-Kd+S==C
print("GLOBAL table (4) consistent; C+^9 exhausted:",75+355==430, " C+^8 kernel:",82-75)
# R219 EULER table
rows={0:{7:1,8:1},1:{3:1,4:5,5:3},2:{0:2,1:3,2:5,3:12,4:7},3:{0:4,1:5,2:1},4:{0:4}}
print("EULER row sums", {n:sum((-1)**s*m for s,m in r.items()) for n,r in rows.items()}, "chi(Q) =", -sum(sum((-1)**s*m for s,m in r.items()) for r in rows.values()))
