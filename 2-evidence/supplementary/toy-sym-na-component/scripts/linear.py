"""Small exact rational/modular linear algebra, standard library only."""
from fractions import Fraction as Q
class Rank:
 def __init__(self,p=1009):self.p=p;self.rows={};self.pivots=[]
 def add(self,vec):
  p=self.p
  assert all(Q(c).denominator==1 for c in vec.values()), 'clear denominators before modular rank'
  v={k:int(c)%p for k,c in vec.items() if int(c)%p}
  while v:
   k=min(v)
   if k not in self.rows:
    a=pow(v[k],-1,p);self.rows[k]={j:x*a%p for j,x in v.items()};self.pivots.append(k);return True
   a=v[k]
   for j,c in self.rows[k].items():
    x=(v.get(j,0)-a*c)%p
    if x:v[j]=x
    elif j in v:del v[j]
  return False
def inverse(a):
 n=len(a);a=[[Q(x) for x in row]+[Q(int(i==j)) for j in range(n)] for i,row in enumerate(a)];d=Q(1)
 for k in range(n):
  j=next(i for i in range(k,n) if a[i][k])
  if j!=k:a[k],a[j]=a[j],a[k];d=-d
  x=a[k][k];d*=x;a[k]=[v/x for v in a[k]]
  for i in range(n):
   if i!=k:
    x=a[i][k]
    if x:a[i]=[v-x*w for v,w in zip(a[i],a[k])]
 return [row[n:] for row in a],d
def coords(cols,v):
 r=Rank()
 for c in cols:assert r.add(c)
 piv=r.pivots;inv,d=inverse([[c.get(i,0) for c in cols] for i in piv])
 sol=[sum(a*Q(v.get(i,0)) for a,i in zip(row,piv)) for row in inv]
 keys=set(v).union(*(set(c) for c in cols))
 assert all(sum(x*Q(c.get(k,0)) for x,c in zip(sol,cols))==Q(v.get(k,0)) for k in keys)
 return sol,d

