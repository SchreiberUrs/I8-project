"""Component extremal SYM scalar symbols: five-brackets, no pure-spinor variables."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import random,json
ROOT=Path(__file__).resolve().parents[1]
def det(a):
 a=[list(map(Q,row)) for row in a];n=len(a);d=Q(1)
 for k in range(n):
  j=next((i for i in range(k,n) if a[i][k]),None)
  if j is None:return Q(0)
  if j!=k:a[k],a[j]=a[j],a[k];d=-d
  x=a[k][k];d*=x
  for i in range(k+1,n):
   y=a[i][k]/x
   for j in range(k+1,n):a[i][j]-=y*a[k][j]
 return d
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def fixture(n,seed):
 rng=random.Random(seed);hs=[tuple(rng.randint(-3,3) for _ in range(5)) for i in range(n-1)]
 return hs+[tuple(-sum(h[j] for h in hs) for j in range(5))]
def zvalues(hs):
 assert len(hs)==7 and all(sum(h[j] for h in hs)==0 for j in range(5))
 # Oriented complementary 5-minors Delta_ij=z_i-z_j; use z_6=0.
 z=[(-1)**(i+6-1)*det([hs[k] for k in range(7) if k not in (i,6)]) for i in range(6)]+[Q(0)]
 return z
def upper(hs):
 z=zvalues(hs);q=[sum((z[i]-z[(i+r)%7])**2 for i in range(7)) for r in (1,2,3)]
 return q[0]-q[1],q[0]-q[2]
def attachment(hs):
 out=[Q(0),Q(0)]
 for i in range(7):
  h=list(hs);h[i]=add(h[i],h[i+1]);del h[i+1]
  for j,v in enumerate(upper(h)):out[j]+=(-1)**i*v
 h=[add(hs[7],hs[0])]+list(hs[1:7])
 for j,v in enumerate(upper(h)):out[j]-=v
 return out
if __name__=='__main__':
 rows=[]
 for seed in range(8):
  hs=fixture(8,seed);v=attachment(hs);rows.append(v);print(seed,list(map(str,v)))
 print('first minor',det(rows[:2]))
 (ROOT/'results/initial-attachment.json').write_text(json.dumps([[str(x) for x in v] for v in rows],indent=2))

