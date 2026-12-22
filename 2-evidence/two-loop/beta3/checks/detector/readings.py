from fractions import Fraction as F
import json
P='/home/claude/P/'
lam=list(map(int,open(P+'I8-round221/structure/short.txt').read().split()))
tr=[l.split() for l in open(P+'I8-round20/sign/trace.log')]
assert [int(t[0]) for t in tr]==list(range(262))
Pcol=[F(t[1]) for t in tr]; rO=[F(t[2]) for t in tr]
assert all(a==-b for a,b in zip(Pcol,rO))
cl=open(P+'I8-round221/structure/corner221.log').read().splitlines()
i0=[i for i,l in enumerate(cl) if l.startswith('index, X2 terms')][0]
rK=[]
for l in cl[i0+1:i0+263]:
    f=l.split(); assert int(f[0])==len(rK); rK.append(F(f[-1]))
assert len(rK)==262
LO=sum(a*b for a,b in zip(lam,rO)); LK=sum(a*b for a,b in zip(lam,rK))
print('lam r(O)=',LO); print('lam r(K)=',LK); print('ratio',LK/LO)
print('r(K)_0, r(O)_0', rK[0], rO[0])
d=[a+F(9,512)*b for a,b in zip(rK,rO)]
print('entries of r(K)+9/512 r(O) nonzero:',sum(x!=0 for x in d))
d=json.load(open(P+'I8-round20/round19/round18/round17/round16/round15/round14/logic/normalized.json'))
phi=[F(int(x),int(d['denominator'])) for x in d['row']]
print('phi r(O)=',sum(a*b for a,b in zip(phi,rO)),' phi P=',sum(a*b for a,b in zip(phi,Pcol)),' phi r(K)=',sum(a*b for a,b in zip(phi,rK)))
